import datetime
from dateutil.relativedelta import relativedelta
import logging
import numpy as np
import pandas as pd
import requests
import warnings

from . import control_data as cd

logger = logging.getLogger(__name__)


# Dictionary to map UI timezone to IANA timezone string to use in Pandas #
TZ_MAPPER = {'GMT':'UTC',
             'EST/EDT':'America/New_York',
             'CST/CDT':'America/Chicago',
             'MST/MDT':'America/Denver',
             'PST/PDT':'America/Los_Angeles',
             'AKST/AKDT':'America/Anchorage',
             'HST':'Pacific/Honolulu',
             'SST':'Pacific/Pago_Pago',
             'ChST':'Pacific/Guam'}


class Assurances:
    def __init__(self, ts, resample_minutes, conversion_fac, time_zone, control_station_id, method_option):
        self.ts = ts
        self.resample_minutes = resample_minutes
        self.conversion_fac = conversion_fac
        self.time_zone = time_zone
        self.control_station_id = control_station_id
        self.method_option = method_option
        
    def assure_no_unreadable_values(self):
        ts = self.ts.rename(columns={self.ts.columns[0]:'time',self.ts.columns[1]:'val'})
        try:
            ts['val'].astype(float)
        except Exception as error:
            bad_val = error.args[0].split(':')[1].replace(' ','').replace("'","")
            ts.loc[ts['val']==bad_val,'val'] = 'NaN'
            ts['val'] = ts['val'].astype(float)
            logger.warning('WARNING: Unreadable value found in data: ' + bad_val + '. Replacing all occurrences with NaNs.')            
        self.ts = ts
        
    def assure_timezone_and_dates_are_parsed(self):
        warning_thrown = False
        error_thrown = False
        with warnings.catch_warnings(record=True) as w:
            try:
                ds = pd.to_datetime(self.ts['time'])
                for warning in w:
                    if issubclass(warning.category, FutureWarning) and "mixed time zones" in str(warning.message):
                        warning_thrown = True
                        break
            except ValueError:
                error_thrown = True
        if warning_thrown or error_thrown: # If a warning or error was thrown, either the data is bad or there must be mixed time zones in a tz aware object. Load in as UTC then convert back to user-specified timezone.
            try:
                ds = pd.to_datetime(self.ts['time'].iloc[0])
                if abs(ds.utcoffset() - pd.Timestamp('1900-1-1',tz=TZ_MAPPER[self.time_zone]).utcoffset()) > datetime.timedelta(seconds=3600):
                    raise RuntimeError('The detected timezone in the data does not match the user-input timezone.')
                else:
                    ds = pd.to_datetime(self.ts['time'],utc=True)
            except ValueError:
                raise ValueError("Timestamps could not be interpreted.")
            else:
                ds = ds.dt.tz_convert(TZ_MAPPER[self.time_zone])
        else:
            if ds.dt.tz is None:  # If the datetimes are tz naive, assign the user specified timezone #
                logger.warning('WARNING: No timezone info detected in the data. Assigning the user input timezone of '+self.time_zone+'.')   
                ds = ds.dt.tz_localize(TZ_MAPPER[self.time_zone], ambiguous=False, nonexistent='shift_forward')
            else:  # If the datetimes are tz aware and converted successfully, check that the internal timezone info matches the user-input timezone
                if abs(ds.iloc[0].utcoffset() - pd.Timestamp('1900-1-1',tz=TZ_MAPPER[self.time_zone]).utcoffset()) > datetime.timedelta(seconds=3600):
                    raise RuntimeError('The detected timezone in the data does not match the user-input timezone.')
        self.ts['time'] = ds
        
    def assure_even_temporal_spacing(self):
        def resamp(ts, interval_want, interval_mean):
            if interval_want < interval_mean:
                logger.warning('WARNING: Input resampling rate is higher than data sampling rate. This may result in unstable behavior. Consider resampling to a lower rate.')
            ti = pd.date_range(ts['time'].iloc[0],ts['time'].iloc[-1],freq=interval_want)
            ts_interp = ts.set_index('time').reindex(ti,method='nearest',tolerance=interval_mean).reset_index().rename(columns={'index':'time'})  # Reinterpolate being careful to preserve gaps #
            return ts_interp         
        ts = self.ts
        ts = ts.groupby('time').first().reset_index()  # Remove duplicates #
        time_diffs_all = ts['time'].diff()
        interval_mean = ts['time'].diff().mean().floor('min')
        if len(time_diffs_all.unique().dropna()) > 1:
            if self.resample_minutes is None:
                interval_want = interval_mean
                logger.warning('WARNING: Input timeseries has uneven temporal spacing. Re-interpolating to a spacing of ' + str(round(interval_want.seconds/60, 2)) + ' minutes per sample.')

            else:
                interval_want = pd.Timedelta(minutes = self.resample_minutes)
                logger.warning('WARNING: Input timeseries has uneven temporal spacing. Re-interpolating to a spacing of ' + str(round(interval_want.seconds/60, 2)) + ' minutes per sample.')
            self.ts = resamp(ts, interval_want, interval_mean)
        else:
            if self.resample_minutes is not None:
                interval_want = pd.Timedelta(minutes = self.resample_minutes)
                logger.warning('WARNING: Re-interpolating to a spacing of ' + str(round(interval_want.seconds/60, 2)) + ' minutes per sample.')
                self.ts = resamp(ts, interval_want, interval_mean)
            else:
                self.ts = ts
                
    def assure_flatlines_are_gaps(self):
        is_flatline = self.ts['val'].diff().abs() < 0.001 * self.conversion_fac
        consecutive_groups = is_flatline.ne(is_flatline.shift()).cumsum()
        group_sizes = consecutive_groups.groupby(consecutive_groups).transform('size')
        is_long_flatline = is_flatline & (group_sizes > 1)
        is_end_of_run = is_long_flatline & is_long_flatline.ne(is_long_flatline.shift(-1))
        is_long_flatline_final = is_long_flatline & ~is_end_of_run
        if is_long_flatline_final.sum() > 0:
            self.ts.loc[is_long_flatline_final,'val'] = np.nan
            logger.warning('WARNING: Flatlines detected. Treating flatlines as missing data.')

    def assure_recent_control_data_is_available(self):
        # If a control station is being used and user-input data extends into the current month, check if verified data at the selected control station for the previous month are available yet or not.
        cutoff = datetime.datetime.now().replace(day=1,hour=0,minute=0,second=0,microsecond=0) - relativedelta(seconds=1)
        if self.control_station_id is not None and self.ts['time'].iloc[-1].tz_localize(None) > cutoff:  # If user-input data exists into the current month, check to see if verified control data exists for last month yet
            prev_month = datetime.datetime.now().month - 1
            if prev_month == 0:
                prev_month = 12
            try:
                cd.Get_Monthly_Means(self.control_station_id, prev_month, cutoff.year, prev_month, cutoff.year, self.time_zone, Conversion=1)  # Just check for monthly mean from previous month
            except RuntimeError:
                time_cutoff = (datetime.datetime.now() - relativedelta(months=1)).replace(day=1,hour=0,minute=0,second=0,microsecond=0) - relativedelta(seconds=1)
                logger.warning('WARNING: The user-input timeseries extends into the current month. Verified data at the selected control station are not yet available for the previous month. Only using data through '+time_cutoff.strftime('%b %d %Y')+'.')
            else:
                time_cutoff = datetime.datetime.now().replace(day=1,hour=0,minute=0,second=0,microsecond=0) - relativedelta(seconds=1)
                logger.warning('WARNING: The user-input timeseries extends into the current month. Verified data at the selected control station are available only through the end of the previous month. Only using data through '+time_cutoff.strftime('%b %d %Y')+'.')
            self.ts = self.ts[self.ts['time'].dt.tz_localize(None) <= time_cutoff]       
                
        
def run(ts, resample_minutes, conversion_fac, time_zone, control_station_id, method_option):
    assurances = Assurances(ts, resample_minutes, conversion_fac, time_zone, control_station_id, method_option)
    assurances.assure_no_unreadable_values()
    assurances.assure_timezone_and_dates_are_parsed()
    assurances.assure_even_temporal_spacing()
    assurances.assure_flatlines_are_gaps()
    assurances.assure_recent_control_data_is_available()
    return assurances.ts
