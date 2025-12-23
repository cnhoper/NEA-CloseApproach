#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Bias/Flat 改正 + 宇宙线去除
生成的 FITS 文件可直接在 MaxIm DL 打开
"""

from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy import units as u
from astropy.nddata import CCDData
import ccdproc as ccdp
from astroscrappy import detect_cosmics


# -------- 用户路径设置 --------
bias_folder_path = Path(r'F:\Y\1m镜观测小行星原始资料\2019年1米镜观测数据\bias')
flat_folder_path = Path(r'F:\Y\1m镜观测小行星原始资料\2019年1米镜观测数据\flat\flatI')
data_folder_path = Path(r'F:\Y\1m镜观测小行星原始资料\2019年1米镜观测数据\M23')
output_folder_path = Path(r'F:\Y\1m镜观测小行星原始资料\2019年1米镜观测数据\M23改正后')


# -------- 工具函数 --------
def read_ccd(path):
    data, hdr = fits.getdata(path, header=True)
    return CCDData(data.astype(np.float32), meta=hdr, unit=u.adu)

def combine_master(folder, method="median"):
    """合成 master bias/flat"""
    files = list(folder.glob("*.fit*"))
    if not files:
        raise RuntimeError(f"{folder} 里没有找到 FITS 文件")

    ccd_list = [read_ccd(f) for f in files]
    combiner = ccdp.Combiner(ccd_list)
    if method == "median":
        master = combiner.median_combine()
    else:
        master = combiner.average_combine()

    return master

def ensure_dir(p: Path):
    p.mkdir(parents=True, exist_ok=True)


# -------- 主处理流程 --------
def process_images(raw_dir, out_dir, master_bias, master_flat):
    ensure_dir(out_dir)

    for f in raw_dir.glob("*"):
        if not f.suffix.lower().startswith(".fit"):
            continue
        if any(k in f.name.lower() for k in ["bias", "flat", "master"]):
            continue

        print(f"处理 {f.name} ...")

        # 读取原始 CCD
        ccd = read_ccd(f)

        # Bias 校正
        ccd = ccdp.subtract_bias(ccd, master_bias)

        # Flat 校正
        ccd = ccdp.flat_correct(ccd, master_flat)

        # 宇宙线去除
        crmask, clean = detect_cosmics(
            ccd.data,
            gain=1.0,
            readnoise=5.0,
            sigclip=5.0,
            sigfrac=0.3,
            objlim=5.0
        )
        clean = clean.astype(np.float32)

        # 更新 Header
        header = ccd.meta
        header["HISTORY"] = "Bias + Flat corrected"
        header["HISTORY"] = "Cosmic rays removed (L.A.Cosmic)"
        header["BITPIX"] = -32  # 32-bit float

        # 输出文件名与原始一致，强制 .fits
        out_name = f.stem + ".fits"
        out_path = out_dir / out_name

        # 保存
        hdu = fits.PrimaryHDU(data=clean, header=header)
        fits.HDUList([hdu]).writeto(out_path, overwrite=True)

        print(f"保存结果: {out_path}")


if __name__ == "__main__":
    print(">>> 合成 master bias ...")
    master_bias = combine_master(bias_folder_path, method="median")
    print(">>> 合成 master flat ...")
    master_flat = combine_master(flat_folder_path, method="median")

    print(">>> 开始处理科学图像 ...")
    process_images(data_folder_path, output_folder_path,
                   master_bias, master_flat)
    print(">>> 处理完成 ✅")
