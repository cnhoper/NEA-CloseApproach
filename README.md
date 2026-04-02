# 近似掩星 代码仓库

本仓库包含用于近似掩星（尤其是小行星掩星）数据处理、像素定位、视差/色差校正、DCR 计算、MCMC 拟合等流程的脚本、笔记本与数据示例。

## 📋 项目概述

本代码仓库提供了完整的近似掩星观测数据处理管道，用于从原始天文图像数据中提取小行星掩星事件的时间和位置信息。该代码与论文《[论文标题]》中的结果直接相关，通过自动化处理流程实现了高精度的掩星事件检测和参数拟合。所有脚本和笔记本均基于Python开发，支持批处理和交互式分析。

### 与论文结果的关系

本仓库中的代码和数据直接支持论文中的主要发现：
- **数据处理管道**：从原始FITS图像到最终的掩星参数（最小距离、最小时间）的完整处理链。
- **色差校正（DCR）**：实现了多波段色差模型，用于校正大气色散对掩星事件定位的影响。
- **MCMC拟合**：使用emcee库进行贝叶斯参数估计，提供了掩星事件的统计不确定性。
- **像素尺度解算**：通过参考星匹配计算图像的像素-天球坐标转换。
- **结果验证**：通过对比不同方法（MCMC vs emcee）的拟合结果，确保方法的鲁棒性。

代码运行后生成的输出文件（如`tmin_dmin_posterior.csv`、`emcee_parameter_samples.csv`）直接对应论文中的图表和数值结果。

## 📂 文件类型、格式和结构

### 文件类型和格式
- **Python脚本 (.py)**：可执行的Python代码，用于批处理数据处理任务。使用UTF-8编码，兼容Python 3.7+。
- **Jupyter笔记本 (.ipynb)**：交互式文档，包含代码、可视化和解释性文本。用于探索性分析和结果展示。
- **配置文件 (.yaml)**：YAML格式的配置参数文件，用于指定数据路径、目标信息等。
- **数据文件**：
  - **FITS (.fits)**：天文图像数据，标准FITS格式。
  - **CSV (.csv)**：表格数据，如星表、拟合结果。
  - **BSP (.bsp)**：JPL小行星历表数据。
  - **其他**：XML、TAB等星表格式文件。

### 仓库结构
```
近似掩星/
├── README.md                           # 项目说明文档
├── LICENSE                             # MIT许可证
├── config.yaml                         # 全局配置文件
├── *.py                                # Python脚本（数据处理核心）
├── *.ipynb                             # Jupyter笔记本（分析和可视化）
├── dcr/                                # 色差校正相关数据
│   ├── reflectance.csv                 # 反射率数据
│   ├── GaiaDR3_Average_Solar_Analogue_Spectrum.csv  # 太阳类似体光谱
│   └── ...                             # 其他光谱和星表数据
├── mcmc_outputs/                       # MCMC拟合输出
│   ├── mcmc_parameter_samples.csv      # 参数样本
│   └── tmin_dmin_posterior.csv         # 后验分布
├── emcee_compare_outputs/              # emcee对比输出
├── figure/                             # 生成的图表
├── 参考论文/                           # 相关论文文档
└── 数据文件                            # FITS图像、历表等
```

## 🔧 依赖项和所需软件

### 系统要求
- **操作系统**：Windows 10+、Linux、macOS
- **Python版本**：3.7 或更高
- **内存**：至少8GB RAM（处理大型FITS文件时）
- **存储**：至少10GB可用空间（包括数据和临时文件）

### 核心依赖包
安装所有依赖：
```bash
pip install numpy pandas scipy astropy pyyaml matplotlib seaborn emcee corner pyfits astroquery
```

详细依赖列表：
- **numpy** (>=1.19.0)：数值计算
- **pandas** (>=1.3.0)：数据处理和分析
- **scipy** (>=1.7.0)：科学计算（优化、统计）
- **astropy** (>=5.0)：天文数据处理（FITS、坐标转换、历表）
- **pyyaml** (>=5.4)：YAML配置文件解析
- **matplotlib** (>=3.4.0)：基础绘图
- **seaborn** (>=0.11.0)：统计可视化
- **emcee** (>=3.1.0)：MCMC采样（贝叶斯拟合）
- **corner** (>=2.2.0)：后验分布可视化
- **pyfits** (astropy.io.fits)：FITS文件处理
- **astroquery** (>=0.4.0)：天文数据查询（Gaia、SDSS等）

### 可选依赖
- **jupyter** (>=1.0.0)：运行笔记本
- **notebook** (>=6.4.0)：Jupyter笔记本服务器

### 安装步骤
1. 创建虚拟环境：
   ```bash
   python -m venv .venv
   # Windows
   .\.venv\Scripts\activate
   # Linux/macOS
   source .venv/bin/activate
   ```

2. 安装依赖：
   ```bash
   pip install -r requirements.txt  # 如果有requirements.txt
   # 或手动安装上述包
   ```

## 📄 脚本和笔记本详细说明

### Python脚本

#### CaculateTargetEphemerisPosition.py
**目的**：计算目标小行星在观测时刻的表观位置和历元信息。
**使用**：从JPL历表或本地BSP文件计算小行星的RA/DEC位置，生成用于匹配的历元数据。
**输入**：config.yaml中的目标信息、观测时间范围。
**输出**：cen_time_ApparentPosition.csv（包含时间、位置、距离等）。
**与论文关系**：提供掩星事件的时间基准，用于计算最小距离时刻。

#### calibrate_bias_flat_cr.py
**目的**：对原始FITS图像进行预处理，包括偏置减除、平场校正和宇宙射线去除。
**使用**：批处理观测图像序列，生成校准后的科学图像。
**输入**：原始FITS文件、偏置和平场帧。
**输出**：calibrated_*.fits（校准后的图像）。
**与论文关系**：确保图像质量，减少噪声对星点检测的影响。

#### downloadCatalog.py
**目的**：从Gaia或其他星表下载目标区域的参考星数据。
**使用**：根据观测场的RA/DEC和半径下载星表，用于后续匹配。
**输入**：config.yaml中的下载参数。
**输出**：gaia_stars.csv或其他星表文件。
**与论文关系**：提供参考星用于像素-天球坐标转换。

#### flatBiasCalibrated.py
**目的**：辅助平场和偏置校准脚本，处理特定类型的校准帧。
**使用**：与calibrate_bias_flat_cr.py配合使用。
**输入**：偏置和平场FITS文件。
**输出**：master_bias.fits、master_flat.fits。
**与论文关系**：支持图像预处理，提高数据质量。

#### match.py / match1.py
**目的**：将检测到的星点与下载的星表进行匹配，建立像素坐标到天球坐标的转换。
**使用**：使用astropy的匹配算法，计算变换矩阵。
**输入**：检测星点列表、星表数据。
**输出**：匹配结果和变换参数。
**与论文关系**：实现精确的像素定位，是掩星时间计算的基础。

#### 平场bias制作.py (Flat Bias Creation)
**目的**：生成主偏置和主平场帧。
**使用**：中值组合多个偏置/平场帧。
**输入**：多个偏置或平场FITS文件。
**输出**：master_bias.fits、master_flat.fits。
**与论文关系**：图像校准的基础步骤。

#### 记录曝光时刻中值.py (Record Exposure Time Median)
**目的**：计算观测序列的曝光时刻中值，用于时间基准。
**使用**：处理FITS头文件中的时间信息。
**输入**：FITS文件序列。
**输出**：exposure_times.csv。
**与论文关系**：提供精确的时间戳用于历元计算。

### Jupyter笔记本

#### main.ipynb
**目的**：主分析笔记本，整合整个数据处理流程。
**使用**：从数据加载到最终结果的可视化。
**内容**：包含所有步骤的代码和图表。
**与论文关系**：演示完整的分析流程，生成论文中的主要图表。

#### astrometrynet.ipynb
**目的**：使用Astrometry.net进行天文图像的自动定位和标定。
**使用**：处理未标定的图像，获得WCS信息。
**输入**：原始FITS图像。
**输出**：标定后的图像和WCS头文件。
**与论文关系**：替代手动匹配，提供自动化的坐标转换。

#### solveDCR.ipynb
**目的**：分析和校正大气色差（DCR）对掩星定位的影响。
**使用**：拟合多波段色差模型，计算校正参数。
**输入**：多色观测数据、光谱信息。
**输出**：DCR校正模型和参数。
**与论文关系**：直接对应论文中的色差分析章节。

#### 主程序.ipynb (Main Program)
**目的**：中文版主程序笔记本，与main.ipynb类似但包含中文注释。
**使用**：完整的处理流程演示。
**与论文关系**：提供本地化版本的分析流程。

#### 解算像素尺寸.ipynb (Calculate Pixel Size)
**目的**：通过参考星匹配计算图像的像素尺度。
**使用**：使用已知距离的星对计算像素/角秒比例。
**输入**：匹配的星点坐标。
**输出**：pixel_scale.arcsec_per_pixel。
**与论文关系**：提供空间分辨率信息，用于位置精度评估。

#### PPC模型参数求解.ipynb (PPC Model Parameter Solving)
**目的**：求解光电中心校正（PPC）模型参数。
**使用**：拟合模型以校正星点位置偏差。
**输入**：观测和计算位置数据。
**输出**：PPC参数和校正结果。
**与论文关系**：提高定位精度，影响最终的掩星参数。

## 🚀 快速启动（Python 环境）
1. **创建虚拟环境（推荐）**
   ```bash
   python -m venv .venv
   .\.venv\Scripts\activate
   ```

2. **安装依赖**（示例依赖，可根据需要补充）
   ```bash
   pip install numpy pandas scipy astropy pyyaml matplotlib seaborn emcee corner astroquery
   ```

3. **配置数据路径**
   编辑 `config.yaml` 中的路径与目标天体信息，确保相关文件存在。

4. **运行核心脚本**
   - 计算天体历元/位置（生成 `cen_time_ApparentPosition.csv`）
     ```bash
     python CaculateTargetEphemerisPosition.py
     ```
   - 影像预处理（偏置、平场、宇宙射线）
     ```bash
     python calibrate_bias_flat_cr.py
     ```

## 🧭 关键文件说明
- `config.yaml`：全局配置入口，包含：
  - `Preprocessing.Path`：原始 FITS 数据文件夹
  - `CatalogDownload`：星表下载范围（RA/DEC/半径/星等）
  - `ephemeris`：JPL/HORIZONS、IMCCE 数据路径
  - `target` / `reference_star`：目标小行星与参考恒星信息
  - `fitting`：拟合相关配置（阶数、输出单位、时间基准）

- `match.py`, `match1.py`：用于将检测到的星点与 Gaia 星表/参考星进行匹配，得到像素坐标与天球坐标的对应关系。

- `solveDCR.ipynb`：色差修正分析过程，包含多波段色差模型及拟合结果展示。

## 📌 使用建议
- **先在 `config.yaml` 里配置好数据路径**，再运行脚本，否则会因为找不到文件而报错。
- 若需要处理新的观测数据，建议先用 `downloadCatalog.py` 获取目标区域星表，然后再运行匹配与拟合流程。
- Notebook 文件适合交互式调试与结果可视化；`.py` 脚本用于批处理任务。

## 📝 开发与贡献
欢迎基于本项目进行扩展：
- 新增自动化数据下载流程（如 Gaia/其他星表）
- 增加更多中继/预处理步骤（如天文摄影的畸变矫正）
- 提供更通用的配置文件/命令行接口

---

如果你需要针对某个模块（如 DCR 校正、MCMC 拟合、像素尺度解算等）提供更详细的使用说明，可以继续告诉我具体你想优化或说明的部分。
