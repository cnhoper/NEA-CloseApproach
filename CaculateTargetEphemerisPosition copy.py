import numpy as np
import pandas as pd
from numpy.polynomial.chebyshev import Chebyshev


class PiecewiseChebyshev:
    """
    分段切比雪夫插值器 (仿 JPL SPK 内部做法)
    """

    def __init__(self, jd, values, deg=12, segment_length=0.02):
        """
        jd             : np.ndarray (JD 时间数组，递增)
        values         : np.ndarray (对应的数值，比如 RA/DEC)
        deg            : int, 每段的切比雪夫阶数 (JPL 常用 8~15)
        segment_length : float, 每段覆盖的天数 (可调，例如 0.5~2 天)
        """
        self.deg = deg
        self.segment_length = segment_length

        self.jd_min = float(jd.min())
        self.jd_max = float(jd.max())

        # 分段边界
        n_segments = int(np.ceil((self.jd_max - self.jd_min) / segment_length))
        self.segments = []
        
        for k in range(n_segments):
            jd_start = self.jd_min + k * segment_length
            jd_end   = min(self.jd_min + (k+1) * segment_length, self.jd_max)

            # 取该段内的数据点
            mask = (jd >= jd_start) & (jd <= jd_end)
            if np.sum(mask) < deg + 1:
                continue  # 数据太少，跳过

            x_norm = np.interp(jd[mask], [jd_start, jd_end], [-1, 1])
            cheb_poly = Chebyshev.fit(x_norm, values[mask], deg)

            self.segments.append((jd_start, jd_end, cheb_poly))

    def __call__(self, jd_query):
        """
        插值查询
        jd_query : float or array-like
        """
        jd_query = np.atleast_1d(jd_query)
        results = np.full(jd_query.shape, np.nan)

        for (jd_start, jd_end, cheb_poly) in self.segments:
            mask = (jd_query >= jd_start) & (jd_query <= jd_end)
            if not np.any(mask):
                continue
            xq = np.interp(jd_query[mask], [jd_start, jd_end], [-1, 1])
            results[mask] = cheb_poly(xq)

        return results if results.size > 1 else results.item()


# ===== 使用示例 =====
# 假设 df 有观测数据
# df = pd.DataFrame({
#     "JD": [...],
#     "RA": [...],   # 度
#     "DEC": [...]   # 度
# })

import pandas as pd
import re
from scipy.interpolate import CubicSpline
import os
from astropy.io import fits
folder_path = r'F:\Y\1m镜观测小行星原始资料\近似掩食\平场矫正后\3.4_2017VR12\c8-4'
# 输入文件路径
file_path = os.path.join(folder_path,'horizons_results.txt')
file_pathIMCCE = os.path.join(folder_path,'imcce.csv')
file_path_airless = os.path.join(folder_path,'horizons_resultsAirless.txt')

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
        'csRA': PiecewiseChebyshev(df['Julian_Date'], df['RA']),
        'csDEC': PiecewiseChebyshev(df['Julian_Date'], df['DEC']),
        'csAzimuth': PiecewiseChebyshev(df['Julian_Date'], df['Azimuth']),
        'csZenithDistance': PiecewiseChebyshev(df['Julian_Date'], df['ZenithDistance']),
        'csAstrometricRA': PiecewiseChebyshev(df['Julian_Date'], df['AstrometricRA']),
        'csAstrometricDEC': PiecewiseChebyshev(df['Julian_Date'], df['AstrometricDEC']),
        'csAPmag': PiecewiseChebyshev(df['Julian_Date'], df['APmag']),
        'LocalSiderealTime':PiecewiseChebyshev(df['Julian_Date'], df['L_Ap_Sid_Time'].astype(float))
    }
def interpolate_data2(df):
    """根据 DataFrame 创建插值函数"""
    return {
        'csRAAirless': PiecewiseChebyshev(df['Julian_Date'], df['RAAirless']),
        'csDECAirless': PiecewiseChebyshev(df['Julian_Date'], df['DECAirless']),
        'csAzimuthAirless': PiecewiseChebyshev(df['Julian_Date'], df['AzimuthAirless']),
        'csZenithDistanceAirless': PiecewiseChebyshev(df['Julian_Date'], df['ZenithDistanceAirless']),
        'csAng-diam':PiecewiseChebyshev(df['Julian_Date'], df['Ang-diam']),
        'csQ':PiecewiseChebyshev(df['Julian_Date'], df['Q'])
    }
def interpolate_data3(df):
    """根据 DataFrame 创建插值函数"""
    return {
        'csLSTimcce': PiecewiseChebyshev(df['JDimcce'], df['LSTimcce']),
        'csRAimcce': PiecewiseChebyshev(df['JDimcce'], df['RAimcce']),
        'csDECimcce': PiecewiseChebyshev(df['JDimcce'], df['DECimcce']),
        'csAzimuthimcce': PiecewiseChebyshev(df['JDimcce'], df['Azimuthimcce']),
        'csZenithDistanceimcce': PiecewiseChebyshev(df['JDimcce'], df['ZenithDistanceimcce']),
        'csPhase': PiecewiseChebyshev(df['JDimcce'], df['Phase']),
        'csdRAcosDEC': PiecewiseChebyshev(df['JDimcce'], df['dRAcosDEC']),
        'csdDEC': PiecewiseChebyshev(df['JDimcce'], df['dDEC']),
    }
    

    
    
def process_fits_files(folder_path, cs_dict,cs_dict_airless,cs_dict_imcce):
    """处理 FITS 文件并返回结果 DataFrame"""
    results = []
    fits_files = [f for f in os.listdir(folder_path) if f.endswith('.fits')]
    
    for fits_file in fits_files:
        file_path = os.path.join(folder_path, fits_file)
        with fits.open(file_path) as hdul:
            jd = hdul[0].header.get('JD')
            centime = hdul[0].header.get('EXPTIME') / 2 / 86400
            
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
    return pd.DataFrame(results)




# 读取数据
df = read_data(file_path)
df['Julian_Date'] = df['Date_________JDUT'].astype(float)
df['RA'] = df['R.A._(rfct-app)'].astype(float)
df['DEC'] = df['DEC_(rfct-app)'].astype(float)
df['Azimuth'] = df['Azimuth_(r-app)'].astype(float)
df['ZenithDistance'] = 90-df['Elevation_(r-app)'].astype('float')
df['AstrometricRA'] = df['R.A.___(ICRF)'].astype(float)
df['AstrometricDEC'] = df['DEC____(ICRF)'].astype(float)
df['APmag'] = df['APmag'].astype(float)

# 读取 Airless 数据
df2 = read_data(file_path_airless)

df2['Julian_Date'] = df2['Date_________JDUT'].astype(float)
df2['RAAirless'] = df2['R.A.__(a-app)'].astype(float)
df2['DECAirless'] = df2['DEC___(a-app)'].astype(float)
df2['AzimuthAirless'] = df2['Azimuth_(a-app)'].astype(float)
df2['ZenithDistanceAirless'] = 90-df2['Elevation_(a-app)'].astype('float')
df2['Ang-diam'] = pd.to_numeric(df2['Ang-diam'], errors='coerce').fillna(0)
df2['Q'] = df2['SN.ang'].astype(float)

df3 = pd.read_csv(file_pathIMCCE,sep=';')

df3['JDimcce'] = df3['Date (undefined)'].astype(float)
df3['LSTimcce'] = df3['TSL (h)'].astype(float)
df3['RAimcce'] = df3['RA (h)'].astype(float)*15
df3['DECimcce'] = df3['DEC (deg)'].astype(float)
df3['Azimuthimcce'] = df3['Az (deg)'].astype(float)
df3['ZenithDistanceimcce'] = 90.0-df3['H (deg)'].astype(float)
df3['Phase'] = df3['Phase (deg)'].astype(float)
df3['dRAcosDEC'] = df3['dRAcosDEC (arcsec/min)'].astype(float)
df3['dDEC'] = df3['dDEC (arcsec/min)'].astype(float)
# 插值
cs_dict = interpolate_data(df)
cs_dict_airless = interpolate_data2(df2)
cs_dict_imcce = interpolate_data3(df3)

# 指定文件夹路径

# 处理 FITS 文件
results_df = process_fits_files(folder_path, cs_dict,cs_dict_airless,cs_dict_imcce)

# 保存结果
output_file_path = os.path.join(folder_path, 'cen_time_ApparentPosition2.csv')
results_df.to_csv(output_file_path, index=False)

import matplotlib.pyplot as plt
import numpy as np

# 原始 IMCCE 数据
jd_raw = df3['JDimcce'].values
lst_raw = df3['LSTimcce'].values
jd_raw = jd_raw[500:1500]
lst_raw = lst_raw[500:1500]
# 在更密的采样点上做插值
jd_dense = np.linspace(jd_raw.min(), jd_raw.max(), 2000)
lst_interp = cs_dict_imcce['csLSTimcce'](jd_dense)

# 绘图
plt.figure(figsize=(10,6))
plt.plot(jd_raw, lst_raw, 'o', label='IMCCE 原始点', alpha=0.7)
plt.plot(jd_dense, lst_interp, '-', label='切比雪夫分段插值')
plt.xlabel("Julian Date")
plt.ylabel("LST (hours)")
plt.legend()
plt.title("IMCCE LST 插值效果 (Chebyshev)")
plt.grid(True)
plt.show()

# 再画残差（插值 - 原始点）
lst_fit = cs_dict_imcce['csLSTimcce'](jd_raw)
residuals = (lst_fit - lst_raw) * 3600  # 转成秒

plt.figure(figsize=(10,4))
plt.plot(jd_raw, residuals, 'o-')
plt.axhline(0, color='k', ls='--')
plt.xlabel("Julian Date")
plt.ylabel("残差 (sec)")
plt.title("LST Chebyshev 插值残差")
plt.grid(True)
plt.show()





# 构建分段插值器，每段 1 天，12 阶切比雪夫
# ra_interp = PiecewiseChebyshev(jd, ra, deg=12, segment_length=1.0)
# dec_interp = PiecewiseChebyshev(jd, dec, deg=12, segment_length=1.0)

