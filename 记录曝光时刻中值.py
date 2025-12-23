import os
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.time import Time, TimeDelta
import yaml

def load_event_config(cfg_file):
    with open(cfg_file, 'r', encoding='utf-8') as f:
        return yaml.safe_load(f)

cfg = load_event_config("config.yaml")
path_str = cfg["Preprocessing"]["Path"]

# 输入目录
fits_dir = os.path.normpath(path_str)

rows = []

# 遍历文件夹下所有 .fits 文件
for fname in os.listdir(fits_dir):
    if not fname.lower().endswith(".fits"):
        continue
    
    fpath = os.path.join(fits_dir, fname)
    try:
        with fits.open(fpath) as hdul:
            hdr = hdul[0].header
            
            # 尝试读取曝光起始时间和曝光时长
            # 常见关键字：DATE-OBS (UTC起始时间), EXPTIME (秒)
            date_obs = hdr.get("DATE-OBS")  # 例如: '2018-03-04T20:15:30.123'
            exptime = hdr.get("EXPTIME", 0.0)  # 秒
            
            if date_obs is None:
                print(f"[WARN] {fname}: 缺少 DATE-OBS")
                continue
            
            # 起始时间 -> astropy Time
            t_start = Time(date_obs, format="isot", scale="utc")
            # 曝光中值时刻
            t_mid = t_start + TimeDelta(exptime / 2.0, format="sec")
            
            rows.append({"FileName": fname, "JD": t_mid.jd})
    
    except Exception as e:
        print(f"[ERROR] 处理 {fname} 出错: {e}")

# 保存到 CSV
out_csv = os.path.join(fits_dir, "fits_exposure_midtime.csv")
df = pd.DataFrame(rows)
df.to_csv(out_csv, index=False)

print(f"已保存结果到 {out_csv}, 共 {len(rows)} 条记录")
