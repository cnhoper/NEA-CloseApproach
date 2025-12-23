import pandas as pd
import re
from scipy.interpolate import CubicSpline
import os
from astropy.io import fits
import yaml
def load_event_config(cfg_file):
    with open(cfg_file, 'r', encoding='utf-8') as f:
        return yaml.safe_load(f)

cfg = load_event_config("config.yaml")
# 输入文件路径
folder_path = os.path.normpath(cfg["Preprocessing"]["Path"])
# file_path = os.path.join(folder_path,'horizons_results.txt')
# file_pathIMCCE = os.path.join(folder_path,'imcce.csv')
# file_path_airless = os.path.join(folder_path,'horizons_resultsAirless.txt')
file_path = os.path.normpath(cfg["ephemeris"]["JPLair"])
file_pathIMCCE = os.path.normpath(cfg["ephemeris"]["imcce"])
file_path_airless = os.path.normpath(cfg["ephemeris"]["JPLairless"])

def read_data(file_path):
    """读取数据文件并返回 DataFrame"""
    with open(file_path, 'r') as file:
        lines = file.readlines()

    headers = None
    rows = []
    data_started = False

    for line in lines:
        line = line.strip()
        if line.startswith('Date__(UT)__HR:MN:SS'):
            headers = [header.strip() for header in re.split(r',', line)]
        if line.startswith('$$SOE'):
            data_started = True
            continue 
        if line.startswith('$$EOE'):
            data_started = False
            continue
        if data_started:
            row = [item.strip() for item in re.split(r',', line)]
            rows.append(row)

    return pd.DataFrame(rows, columns=headers)

def interpolate_data(df):
    """根据 DataFrame 创建插值函数"""
    return {
        'csRA': CubicSpline(df['Julian_Date'], df['RA']),
        'csDEC': CubicSpline(df['Julian_Date'], df['DEC']),
        'csAzimuth': CubicSpline(df['Julian_Date'], df['Azimuth']),
        'csZenithDistance': CubicSpline(df['Julian_Date'], df['ZenithDistance']),
        'csAstrometricRA': CubicSpline(df['Julian_Date'], df['AstrometricRA']),
        'csAstrometricDEC': CubicSpline(df['Julian_Date'], df['AstrometricDEC']),
        'csAPmag': CubicSpline(df['Julian_Date'], df['APmag']),
        'LocalSiderealTime':CubicSpline(df['Julian_Date'], df['L_Ap_Sid_Time'])
    }
def interpolate_data2(df):
    """根据 DataFrame 创建插值函数"""
    return {
        'csRAAirless': CubicSpline(df['Julian_Date'], df['RAAirless']),
        'csDECAirless': CubicSpline(df['Julian_Date'], df['DECAirless']),
        'csAzimuthAirless': CubicSpline(df['Julian_Date'], df['AzimuthAirless']),
        'csZenithDistanceAirless': CubicSpline(df['Julian_Date'], df['ZenithDistanceAirless']),
        'csAng-diam':CubicSpline(df['Julian_Date'], df['Ang-diam']),
        'csQ':CubicSpline(df['Julian_Date'], df['Q'])
    }
def interpolate_data3(df):
    """根据 DataFrame 创建插值函数"""
    return {
        'csLSTimcce': CubicSpline(df['JDimcce'], df['LSTimcce']),
        'csRAimcce': CubicSpline(df['JDimcce'], df['RAimcce']),
        'csDECimcce': CubicSpline(df['JDimcce'], df['DECimcce']),
        'csAzimuthimcce': CubicSpline(df['JDimcce'], df['Azimuthimcce']),
        'csZenithDistanceimcce': CubicSpline(df['JDimcce'], df['ZenithDistanceimcce']),
        'csPhase': CubicSpline(df['JDimcce'], df['Phase']),
        'csdRAcosDEC': CubicSpline(df['JDimcce'], df['dRAcosDEC']),
        'csdDEC': CubicSpline(df['JDimcce'], df['dDEC']),
    }
    

    
    
def process_fits_files(folder_path, cs_dict,cs_dict_airless,cs_dict_imcce):
    """处理 FITS 文件并返回结果 DataFrame"""
    results = []
    fits_files = [f for f in os.listdir(folder_path) if f.endswith('.fits')]
    
    for fits_file in fits_files:
        file_path = os.path.join(folder_path, fits_file)
        try:
            with fits.open(file_path) as hdul:
                jd = hdul[0].header.get('JD')
                centime = hdul[0].header.get('EXPTIME') / 2 / 86400 if 'EXPTIME' in hdul[0].header else 0
                if jd is not None:
                    results.append({
                        'File Name': fits_file,
                        'JD': jd + centime,
                        'ApparentRA': cs_dict['csRA'](jd),
                        'ApparentDEC': cs_dict['csDEC'](jd),
                        'Azimuth': cs_dict['csAzimuth'](jd),
                        'ZenithDistance': cs_dict['csZenithDistance'](jd),
                        
                        'ApparentRAAirless': cs_dict_airless['csRAAirless'](jd),
                        'ApparentDECAirless': cs_dict_airless['csDECAirless'](jd),
                        'AzimuthAirless': cs_dict_airless['csAzimuthAirless'](jd),
                        'ZenithDistanceAirless': cs_dict_airless['csZenithDistanceAirless'](jd),
                        
                        'AstrometricRA': cs_dict['csAstrometricRA'](jd),
                        'AstrometricDEC': cs_dict['csAstrometricDEC'](jd),
                        'APmag': cs_dict['csAPmag'](jd),
                        'LocalSiderealTime':cs_dict['LocalSiderealTime'](jd),
                        'Ang-diam':cs_dict_airless['csAng-diam'](jd),
                        'Q':cs_dict_airless['csQ'](jd),
                        
                        'LSTimcce': cs_dict_imcce['csLSTimcce'](jd),
                        'RAimcce': cs_dict_imcce['csRAimcce'](jd),
                        'DECimcce': cs_dict_imcce['csDECimcce'](jd),
                        'Azimuthimcce': cs_dict_imcce['csAzimuthimcce'](jd),
                        'ZenithDistanceimcce': cs_dict_imcce['csZenithDistanceimcce'](jd),
                        'Phase': cs_dict_imcce['csPhase'](jd),
                        'dRAcosDEC': cs_dict_imcce['csdRAcosDEC'](jd),
                        'dDEC': cs_dict_imcce['csdDEC'](jd),
                        
                    })
        except Exception as e:
            print(f"⚠️ 跳过无效文件: {fits_file} ({e})")
            continue


    return pd.DataFrame(results)




# 读取数据
df = read_data(file_path)
df['Julian_Date'] = df['Date_________JDUT']
df['RA'] = df['R.A._(rfct-app)']
df['DEC'] = df['DEC_(rfct-app)']
df['Azimuth'] = df['Azimuth_(r-app)']
df['ZenithDistance'] = 90-df['Elevation_(r-app)'].astype('float')
df['AstrometricRA'] = df['R.A.___(ICRF)']
df['AstrometricDEC'] = df['DEC____(ICRF)']
df['APmag'] = df['APmag']

# 读取 Airless 数据
df2 = read_data(file_path_airless)

df2['Julian_Date'] = df2['Date_________JDUT']
df2['RAAirless'] = df2['R.A.__(a-app)']
df2['DECAirless'] = df2['DEC___(a-app)']
df2['AzimuthAirless'] = df2['Azimuth_(a-app)']
df2['ZenithDistanceAirless'] = 90-df2['Elevation_(a-app)'].astype('float')
df2['Ang-diam'] = pd.to_numeric(df2['Ang-diam'], errors='coerce').fillna(0)
df2['Q'] = df2['SN.ang']

df3 = pd.read_csv(file_pathIMCCE,sep=';')

df3['JDimcce'] = df3['Date (undefined)']
df3['LSTimcce'] = df3['TSL (h)']
df3['RAimcce'] = df3['RA (h)']*15
df3['DECimcce'] = df3['DEC (deg)']
df3['Azimuthimcce'] = df3['Az (deg)']
df3['ZenithDistanceimcce'] = 90.0-df3['H (deg)']
df3['Phase'] = df3['Phase (deg)']
df3['dRAcosDEC'] = df3['dRAcosDEC (arcsec/min)']
df3['dDEC'] = df3['dDEC (arcsec/min)']
# 插值
cs_dict = interpolate_data(df)
cs_dict_airless = interpolate_data2(df2)
cs_dict_imcce = interpolate_data3(df3)

# 指定文件夹路径

# 处理 FITS 文件
results_df = process_fits_files(folder_path, cs_dict,cs_dict_airless,cs_dict_imcce)

# 保存结果
output_file_path = os.path.join(folder_path, 'cen_time_ApparentPosition.csv')
results_df.to_csv(output_file_path, index=False)

