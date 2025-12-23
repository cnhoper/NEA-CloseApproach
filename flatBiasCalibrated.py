#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
flatBiasCalibrated.py
天文 CCD 数据预处理：
1) 合成 master bias / master flat
2) Bias/Flat 校正
3) 宇宙线去除 (L.A.Cosmic)
4) I 波段/近红外 条纹干扰 (fringe) 模板减法
"""

from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy import units as u
from astropy.nddata import CCDData
import ccdproc as ccdp
from astroscrappy import detect_cosmics


# ================== 手动设置路径 ==================
bias_folder_path = Path(r"F:\Y\1m20181111-1113\20181111\bias")
flat_folder_path = Path(r"F:\Y\1m20181111-1113\20181111\flat\flatI")
data_folder_path = Path(r"F:\Y\1m20181111-1113\20181111\Nea433")
output_folder_path = Path(r"F:\Y\1m镜观测小行星原始资料\近似掩食\平场矫正后\NEA_11.11_433")
fringe_template_path = None  # 例如 Path(r"F:\Y\...\fringe_template.fits")，没有就设为 None


# ================== 工具函数 ==================
def read_ccd(path):
    """读取 FITS 并转为 CCDData"""
    data, hdr = fits.getdata(path, header=True)
    return CCDData(data.astype(np.float32), meta=fits.Header(hdr), unit=u.adu)


def save_primary_fits(path, data, header):
    """保存为 PrimaryHDU，float32，保证 MaxIm DL 兼容"""
    if not isinstance(header, fits.Header):
        header = fits.Header(header)
    hdu = fits.PrimaryHDU(data=data.astype(np.float32), header=header)
    hdu.writeto(path, overwrite=True)
    print(f"保存: {path}")


def combine_frames(file_list, method="median"):
    """合成 master 帧"""
    ccd_list = [read_ccd(f) for f in file_list]
    combiner = ccdp.Combiner(ccd_list)

    if method == "median":
        master = combiner.median_combine()
    elif method == "average":
        master = combiner.average_combine()
    else:
        raise ValueError("method 必须是 median 或 average")

    return master


def is_science_frame(name: str):
    """判断是否是科学图像，排除 bias/flat/master"""
    lower = name.lower()
    return not any(k in lower for k in ["bias", "flat", "master"])


def ensure_dir(p: Path):
    p.mkdir(parents=True, exist_ok=True)


# ================== 主处理函数 ==================
def process_images(raw_dir, out_dir, master_bias, master_flat, fringe_template=None):
    ensure_dir(out_dir)

    print("加载 Master Bias/Flat ...")
    bias_ccd = read_ccd(master_bias) if master_bias else None
    flat_ccd = read_ccd(master_flat) if master_flat else None
    fringe_ccd = read_ccd(fringe_template) if fringe_template else None

    for f in Path(raw_dir).glob("*.fit*"):
        if not is_science_frame(f.name):
            continue

        print(f"处理 {f.name} ...")
        ccd = read_ccd(f)

        # Bias 校正
        if bias_ccd is not None:
            ccd = ccdp.subtract_bias(ccd, bias_ccd)

        # Flat 校正
        if flat_ccd is not None:
            ccd = ccdp.flat_correct(ccd, flat_ccd)

        # Fringe 干扰校正（如果提供了模板）
        if fringe_ccd is not None:
            scale = np.median(ccd.data) / np.median(fringe_ccd.data)
            ccd.data = ccd.data - fringe_ccd.data * scale
            ccd.meta["HISTORY"] = f"Fringe pattern subtracted (scale={scale:.3f})"

        # 宇宙线去除
        crmask, clean = detect_cosmics(
            ccd.data,
            gain=1.0,
            readnoise=5.0,
            sigclip=5.0,
            sigfrac=0.3,
            objlim=5.0
        )

        # 保存结果
        header = ccd.meta
        header["HISTORY"] = "Bias/Flat corrected"
        header["HISTORY"] = "Cosmic rays removed (L.A.Cosmic)"
        header["BITPIX"] = -32  # 32-bit float
        out_path = out_dir / (f.stem + ".fits")
        save_primary_fits(out_path, clean, header)


# ================== 主程序入口 ==================
if __name__ == "__main__":
    ensure_dir(output_folder_path)

    # -------- 合成 master bias --------
    master_bias = None
    bias_files = list(bias_folder_path.glob("*.fit*"))
    if bias_files:
        print("1) 合成 master_bias ...")
        master_bias_ccd = combine_frames(bias_files, method="median")
        save_primary_fits(output_folder_path / "master_bias.fits",
                          master_bias_ccd.data, master_bias_ccd.meta)
        master_bias = output_folder_path / "master_bias.fits"

    # -------- 合成 master flat --------
    master_flat = None
    flat_files = list(flat_folder_path.glob("*.fit*"))
    if flat_files:
        print("2) 合成 master_flat ...")
        master_flat_ccd = combine_frames(flat_files, method="median")
        save_primary_fits(output_folder_path / "master_flat.fits",
                          master_flat_ccd.data, master_flat_ccd.meta)
        master_flat = output_folder_path / "master_flat.fits"

    # -------- 处理科学图像 --------
    print("3) 处理科学图像 ...")
    process_images(data_folder_path, output_folder_path,
                   master_bias, master_flat, fringe_template_path)
