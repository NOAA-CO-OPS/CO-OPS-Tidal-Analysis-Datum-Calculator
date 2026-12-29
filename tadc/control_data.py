"""CO-OPS API data retrieval functions for CO-OPS Datums Calculator"""

from datetime import datetime, date, time, timedelta
import logging
import numpy as np
import pandas as pd
import requests
import time
logger = logging.getLogger(__name__)


from . import tides as tf


def Get_Monthly_Means(Control_Station_ID, Begin_Month, Begin_Year, End_Month, End_Year, Time_Zone, Conversion):
    #This function retrieves the control station's monthly means using CO-OPS data api
    if Time_Zone == 'GMT':
        tz = 'gmt'
    else:
        tz = 'lst_ldt'  # Assume that if data was passed in non-GMT, it is in local time, and the control station is in the same time zone
        
    end_days = tf.Last_Day_In_Month(int(End_Year),int(End_Month))
    begin_m_str = f"{int(Begin_Month):02d}"
    end_m_str = f"{int(End_Month):02d}"
    end_d_str = f"{int(end_days):02d}"

    begin_date = f"{Begin_Year}{begin_m_str}01"
    end_date = f"{End_Year}{end_m_str}{end_d_str}"

    url = ("https://api.tidesandcurrents.noaa.gov/api/prod/datagetter?"
        f"begin_date={begin_date}&end_date={end_date}&station={Control_Station_ID}"
        f"&product=monthly_mean&datum=STND&units=metric&time_zone={tz}&application=TADC&format=json")
    for attempt in range(5):
        try:
            r = requests.get(url)
            r.raise_for_status()
            res_json = r.json()
            break
        except requests.exceptions.RequestException as e:
            if attempt == 4:
                raise RuntimeError('Control data download from CO-OPS API failed, please wait a few minutes and try again.')
            else:
                time.sleep(2)

    if 'data' not in res_json:
        raise RuntimeError('Control station monthly means data are not available. Please select a different control station.')
    
    MM = pd.DataFrame(r.json()['data'])
    mos_subordinate = pd.date_range(begin_date,end_date,freq='MS').to_pydatetime()
    mos_control = np.array([datetime(int(MM.iloc[i]['year']),int(MM.iloc[i]['month']),1) for i in range(len(MM))])
    if len(mos_control) != len(mos_subordinate):
        MM = MM[[mos_control[i] in mos_subordinate for i in range(len(mos_control))]].reset_index(drop=True)
    datum_cols = ['highest', 'MHHW', 'MHW', 'MSL', 'MLW', 'MLLW', 'lowest']
    for c in datum_cols:
        if c in MM.columns:
            MM[c] = pd.to_numeric(MM[c], errors='coerce') * Conversion
        else:
            MM[c] = np.nan
    MM_lists = [MM[datum_cols].iloc[i].values.tolist() for i in range(len(MM))]
    return MM_lists


def Get_High_Lows(Control_Station_ID, Start_DT, End_DT, Time_Zone, Conversion):
    #This function retrieves control station high and low tides using CO-OPS data api
    if Time_Zone == 'GMT':
        tz = 'gmt'
    else:
        tz = 'lst_ldt'  # Assume that if data was passed in non-GMT, it is in local time, and the control station is in the same time zone

    if End_DT - Start_DT > timedelta(days=365):
        chunks = pd.date_range(Start_DT, End_DT, periods=int(np.ceil((End_DT - Start_DT).days/365))+1)
    else:
        chunks = (Start_DT, End_DT)

    hl_chunks = []
    for i in range(len(chunks)-1):
        start_dt = chunks[i]
        end_dt = chunks[i+1]

        start_datestr = datetime.strftime(start_dt,'%Y%m%d')
        end_datestr = datetime.strftime(end_dt,'%Y%m%d')

        url1 = 'https://api.tidesandcurrents.noaa.gov/api/prod/datagetter?'
        url2 = 'begin_date=' + start_datestr + '&end_date=' + end_datestr + '&station=' + str(Control_Station_ID)
        url3 = '&product=High_low&datum=stnd&units=metric&time_zone='+tz+'&application=TADC&format=json'
        for attempt in range(5):
            try:
                r = requests.get(url1 + url2 + url3)
                r.raise_for_status()
                if 'data' in r.json():
                    hl_chunks.append(pd.DataFrame(r.json()['data']))
                else:
                    fill_t = pd.date_range(start_dt,end_dt,freq='6h')
                    fill = pd.DataFrame({'t':fill_t,'v':np.nan,'ty':'unknown','f':'unknown'})
                    hl_chunks.append(fill)
                break
            except requests.exceptions.RequestException as e:
                if attempt == 4:
                    raise RuntimeError('Control data download from CO-OPS API failed, please wait a few minutes and try again.')
                else:
                    time.sleep(2)            

    HL = pd.concat(hl_chunks,ignore_index=True)
    HL['t'] = pd.to_datetime(HL['t'])
    HL['v']  = HL['v'].astype(float) * Conversion
    HL['ty'] = [HL['ty'].iloc[i].replace(' ','') for i in range(len(HL))]
    HL_lists = [HL[['t','v','ty']].iloc[i].values.tolist() for i in range(len(HL))]  # Convert to the list of lists format needed by run.py #
    vals = [str(HL_lists[i][1]) for i in range(len(HL_lists))]
    if len(set(vals)) == 1:
        raise RuntimeError('Control station high/low data are not available. Please select a different control station.')        
    return HL_lists


def Get_Accepted_Datums(Station_ID, epoch_start_year, Time_Zone, Conversion):
    #This function retrieves the accepted control station datums using CO-OPS metadata api      
    five_yr_modified_stns = [9455760,9454240,9452210,9452400,9457292,9455500,9453220,8761724]
    
    if epoch_start_year == 1983:
        url = 'https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi/stations/' + str(Station_ID) + '/datums.json?units=metric'
        for attempt in range(5):
            try:
                r = requests.get(url)
                r.raise_for_status()
                datums = pd.DataFrame(r.json()['datums'])
                break
            except requests.exceptions.RequestException as e:
                if attempt == 4:
                    raise RuntimeError('Control data download from CO-OPS API failed, please wait a few minutes and try again.')
                else:
                    time.sleep(2) 
        SD = []
        for datum in ['MHHW','MHW','DTL','MTL','MSL','MLW','MLLW','GT','MN','DHQ','DLQ','NAVD88','LWI','HWI']:
            try:
                val = datums.loc[datums['name'] == datum,'value'].values[0]
            except IndexError:
                SD.append(np.nan)
            else:
                if datum not in ['LWI','HWI']:
                    SD.append(val * Conversion)
                else:
                    SD.append(val)
    else:
        if epoch_start_year == 2002:
            logger.warning(('WARNING: You have requested to compute datums for your data relative to the 2002-2020 National Tidal Datum Epoch, ' +
                            'which has not yet been released by NOAA. Preliminary, unofficial datums at the selected control station have been computed ' +
                            'and used to adjust your data. These control datums may be different from those that are planned to be officially released ' +
                            'in early 2029 and should be used for planning purposes only. The chosen control station should have similar tidal characteristics ' +
                            'to the subordinate station. More details on choosing a suitable control station can be found here: ' +
                            'https://access.co-ops.nos.noaa.gov/datumcalc/docs/FAQs.pdf.'))
        else:
            logger.warning(('WARNING: You have requested to compute datums for your data relative to a custom 19 yr Datum Epoch. Preliminary, unofficial datums ' +
                            'at the selected control station will be computed and used to adjust your data. These control datums should be used for planning purposes only. ' +
                            'The chosen control station should have similar tidal characteristics to the subordinate station. More details on choosing a suitable control ' +
                            'station can be found here: https://access.co-ops.nos.noaa.gov/datumcalc/docs/FAQs.pdf.'))            
        mm = Get_Monthly_Means(Station_ID,
                               1,
                               epoch_start_year,
                               12,
                               epoch_start_year + 18,
                               Time_Zone,
                               Conversion)
        MM = pd.DataFrame(mm,columns=['highest','MHHW','MHW','MSL','MLW','MLLW','lowest'])
        if len(MM) >= 120 and int(Station_ID) not in five_yr_modified_stns:
            if len(MM) < 192: # If less than 16 years of data, throw a warning #
                logger.warning(('WARNING: Control station is missing more than 3 yr of data for the selected 19 year epoch. ' +
                                'Control datums may be unreliable. Consider choosing a different control station.'))
            MHHW = MM['MHHW'].mean()
            MHW = MM['MHW'].mean()
            MSL = MM['MSL'].mean()
            MLW = MM['MLW'].mean()
            MLLW = MM['MLLW'].mean()
            MTL = 0.5 * (MHW + MLW)
            DTL = 0.5 * (MHHW + MLLW)
            GT = MHHW - MLLW
            MN = MHW - MLW
            DHQ = MHHW - MHW
            DLQ = MLW - MLLW
            NAVD88 = np.nan
            LWI = np.nan
            HWI = np.nan
            SD = [MHHW,MHW,DTL,MTL,MSL,
                  MLW,MLLW,GT,MN,DHQ,
                  DLQ,NAVD88,LWI,HWI]              
        else:
            raise RuntimeError('Control station is missing more than 9 yr of data for the selected 19 year epoch. Please select a different control station.')
    return SD



def Get_SubMethod(Station_ID):
    #This function checks if the control station is a West coast/Pacific or  East Coast/Gulf Coast/Caribbean Island station
    #for choosing datum computation method
    for attempt in range(5):
        try:
            url = 'https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi/stations/' + str(Station_ID) + '.json?units=metric'
            r = requests.get(url)
            r.raise_for_status()
            lon = r.json()['stations'][0]['lng']
            break
        except requests.exceptions.RequestException as e:
            if attempt == 4:
                raise RuntimeError('Control data download from CO-OPS API failed, please wait a few minutes and try again.')
            else:
                time.sleep(2) 
    if lon < -100:
        return('Standard')
    else:
        return('Modified')


def Get_Station_Name(Station_ID):
    for attempt in range(5):
        try:
            url = 'https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi/stations/' + str(Station_ID) + '.json?units=english'
            r = requests.get(url)
            name = r.json()['stations'][0]['name'] + ', ' + r.json()['stations'][0]['state']
            break
        except:
            if attempt == 4:
                raise RuntimeError('Control data download from CO-OPS API failed, please wait a few minutes and try again.')
            else:
                time.sleep(2)             
    return name



