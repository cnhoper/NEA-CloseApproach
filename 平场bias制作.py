from ccdproc import CCDData, Combiner, subtract_bias
from pathlib import Path
from astropy.io import fits
import numpy as np

# ----------------- 配置路径 -----------------
data_dir = Path(r'F:\Y\1m20181111-1113\20181111\bias')

# 找 bias 和 flat 文件
bias_files = list(data_dir.glob("*bias*.fits"))
flat_files = list(data_dir.glob("*flat*.fits"))

# 按滤镜分类
flat_groups = {
    "B": [f for f in flat_files if "B" in str(f)],
    "I": [f for f in flat_files if "I" in str(f)],
    "R": [f for f in flat_files if "R" in str(f)],
    "V": [f for f in flat_files if "V" in str(f)],
}

# ----------------- 合成 master bias -----------------
print("正在合成 master bias ...")
biases = [CCDData.read(fn, unit="adu") for fn in bias_files]
combiner = Combiner(biases)
master_bias = combiner.median_combine()

# 保存为 float32 FITS
hdu = fits.PrimaryHDU(master_bias.data.astype(np.float32))
fits.HDUList([hdu]).writeto(data_dir / "master_bias.fit", overwrite=True)
print("完成: master_bias.fit")

# ----------------- 合成各滤镜 master flat -----------------
for flt, files in flat_groups.items():
    if not files:
        print(f"未找到 {flt} 滤镜的 flat 文件，跳过。")
        continue

    print(f"正在合成 {flt} 滤镜 master flat ...")
    flats = [CCDData.read(fn, unit="adu") for fn in files]
    flats_corr = [subtract_bias(d, master_bias) for d in flats]

    # 归一化（除以平均值）
    flats_norm = []
    for f in flats_corr:
        norm_data = f.data / np.mean(f.data)
        flats_norm.append(CCDData(norm_data, unit="adu", meta=f.meta))

    combiner = Combiner(flats_norm)
    master_flat = combiner.median_combine()

    # 保存为 float32 FITS
    hdu = fits.PrimaryHDU(master_flat.data.astype(np.float32))
    fits.HDUList([hdu]).writeto(data_dir / f"master_flat_{flt}.fit", overwrite=True)
    print(f"完成: master_flat_{flt}.fit")

print("✅ 所有 master bias 和 master flats 已生成！")
