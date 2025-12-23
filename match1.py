import numpy as np
import pandas as pd
from collections import defaultdict, Counter

# ---------- 工具函数 ----------

def generate_combinations(n):
    if n < 2:
        return np.empty((0, 2), dtype=int)
    i, j = np.triu_indices(n, k=1)
    return np.column_stack([i, j])

def find_densest_value(data, num_bins=360, lo=0.0, hi=360.0):
    if data.size == 0:
        return np.nan
    counts, bin_edges = np.histogram(data, bins=num_bins, range=(lo, hi))
    max_bin = np.argmax(counts)
    return 0.5 * (bin_edges[max_bin] + bin_edges[max_bin + 1])

def PlateModel_4Const(Xi, Yi, Xc, Yc):
    """
    解 4 常数相似变换：
      Xc = a*X - b*Y + c
      Yc = b*X + a*Y + d
    用最小二乘避免病态。返回 dp = [a, b, c, d]
    """
    Xi = np.asarray(Xi, float)
    Yi = np.asarray(Yi, float)
    Xc = np.asarray(Xc, float)
    Yc = np.asarray(Yc, float)
    n = Xi.size
    if n < 2:
        raise ValueError("需要至少2个匹配点来解4常数模型。")
    # 线性化：A @ p = b
    # [ X -Y 1 0 ] [a]   [Xc]
    # [ Y  X 0 1 ] [b] = [Yc]
    A = np.zeros((2*n, 4), dtype=float)
    b = np.zeros((2*n,), dtype=float)
    A[0::2, 0] = Xi
    A[0::2, 1] = -Yi
    A[0::2, 2] = 1.0
    A[1::2, 0] = Yi
    A[1::2, 1] = Xi
    A[1::2, 3] = 1.0
    b[0::2] = Xc
    b[1::2] = Yc
    p, *_ = np.linalg.lstsq(A, b, rcond=None)
    return p  # a,b,c,d

def apply_plate_forward(X, Y, dp):
    a, b, c, d = map(float, dp)
    Xc = a*X - b*Y + c
    Yc = b*X + a*Y + d
    return Xc, Yc

def apply_plate_inverse(Xc, Yc, dp):
    a, b, c, d = map(float, dp)
    denom = a*a + b*b
    if denom <= 0:
        raise ValueError("无效的相似变换参数（a^2 + b^2 <= 0）")
    X = ( a*(Xc - c) + b*(Yc - d) ) / denom
    Y = ( -b*(Xc - c) + a*(Yc - d) ) / denom
    return X, Y

def angular_distance(RA1, Dec1, RA2, Dec2):
    RA1 = np.radians(RA1); Dec1 = np.radians(Dec1)
    RA2 = np.radians(RA2); Dec2 = np.radians(Dec2)
    # 数值安全：cos θ = ... 裁剪到 [-1,1]
    cosang = np.sin(Dec1)*np.sin(Dec2) + np.cos(Dec1)*np.cos(Dec2)*np.cos(RA1-RA2)
    cosang = np.clip(cosang, -1.0, 1.0)
    return np.degrees(np.arccos(cosang))

def celestial_coordinate_to_tangential_plane(CatRA, CatDEC, PointRA, PointDEC):
    ra = np.radians(CatRA); dec = np.radians(CatDEC)
    ra0 = np.radians(PointRA); dec0 = np.radians(PointDEC)
    cosd = np.cos(dec); sind = np.sin(dec)
    cosd0 = np.cos(dec0); sind0 = np.sin(dec0)
    dra = ra - ra0
    cosdra = np.cos(dra); sindra = np.sin(dra)
    denom = sind*sind0 + cosd*cosd0*cosdra
    # 避免除零
    denom = np.where(np.abs(denom) < 1e-15, np.sign(denom)*1e-15, denom)
    Xi = (cosd * sindra) / denom
    Eta = (sind*cosd0 - cosd*sind0*cosdra) / denom
    return Xi, Eta  # 近似单位：弧度（切平面）

# ---------- 主流程 ----------

def match(catalog_data, centring_data,
          pix_scale_arcsec=0.42,
          max_image_stars=30, seed_image_for_pairs=8,
          max_catalog_stars=1200,
          pair_distance_tol_arcsec=1.0,
          angle_window_deg=1.0,
          min_votes=2,
          verbose=True):
    """
    返回：
      TableMatch: 匹配结果表
      extras: dict，包含 dp(4常数), center(ra0,dec0), residuals(arcsec), indices 等
    """
    # 读取并截断
    Xi = np.asarray(centring_data['Xcentroid'].values, float)[:max_image_stars]
    Yi = np.asarray(centring_data['Ycentroid'].values, float)[:max_image_stars]
    Hi = np.asarray(centring_data['Flux'].values, float)[:max_image_stars]

    SID = np.asarray(catalog_data['source_id'].values)
    RAc = np.asarray(catalog_data['ra'].values, float)
    DECc = np.asarray(catalog_data['dec'].values, float)
    Magc = np.asarray(catalog_data['phot_g_mean_mag'].values, float)

    n_img = Xi.size
    if n_img < 3:
        raise ValueError("图像上识别的星数量小于3颗！")

    # 用前 seed_image_for_pairs 颗图像星构造组合
    k_img = min(seed_image_for_pairs, n_img)
    Xi1 = Xi[:k_img]; Yi1 = Yi[:k_img]

    # 目录截断
    n_cat = SID.size
    k_cat = min(max_catalog_stars, n_cat)
    RAc1 = RAc[:k_cat]; DECc1 = DECc[:k_cat]

    # 组合（注意使用实际长度）
    ImagCombT = generate_combinations(k_img)
    CatCombT  = generate_combinations(k_cat)

    if ImagCombT.size == 0 or CatCombT.size == 0:
        raise ValueError("可用于配对的组合为空。")

    # 图像距离与角度（角度以 0~360 定义）
    X1 = Xi1[ImagCombT[:, 0]]; Y1 = Yi1[ImagCombT[:, 0]]
    X2 = Xi1[ImagCombT[:, 1]]; Y2 = Yi1[ImagCombT[:, 1]]
    dx = X2 - X1; dy = Y2 - Y1
    ImagDis_pix = np.hypot(dx, dy)
    # 防零
    ImagDis_pix = np.where(ImagDis_pix < 1e-12, 1e-12, ImagDis_pix)
    # 定义角度为从点1指向点2相对于+Y的夹角（你原定义），这里统一用 atan2(x, y)
    ImagAng = np.degrees(np.arctan2(dx, dy))
    ImagAng[ImagAng < 0] += 360
    ImagDis_as = ImagDis_pix * float(pix_scale_arcsec)

    # 星表距离与角度（在切平面上求方向角）
    CR1 = RAc1[CatCombT[:, 0]]; CD1 = DECc1[CatCombT[:, 0]]
    CR2 = RAc1[CatCombT[:, 1]]; CD2 = DECc1[CatCombT[:, 1]]
    # 两点中点作为临时投影中心以稳定方向角
    RA_mid = 0.5 * (CR1 + CR2)
    DEC_mid = 0.5 * (CD1 + CD2)
    Xc_pair, Yc_pair = celestial_coordinate_to_tangential_plane(CR2, CD2, RA_mid, DEC_mid)
    # 角度
    CatAng = np.degrees(np.arctan2(Xc_pair, Yc_pair))
    CatAng[CatAng < 0] += 360
    # 距离（角秒）
    CatDis_as = angular_distance(CR1, CD1, CR2, CD2) * 3600.0

    # 距离粗筛选
    dist_mat = np.abs(ImagDis_as[:, None] - CatDis_as[None, :])
    ii, jj = np.where(dist_mat < float(pair_distance_tol_arcsec))
    if ii.size == 0:
        raise RuntimeError("未找到通过距离粗筛的组合，请放宽阈值或检查像元尺度。")

    # 角度投票
    ang_diff = ImagAng[ii] - CatAng[jj]
    ang_diff %= 360.0  # 映射到 [0,360)
    mode_ang = find_densest_value(ang_diff)
    if np.isnan(mode_ang):
        raise RuntimeError("角度众值估计失败。")
    keep = (np.abs((ang_diff - mode_ang + 180) % 360 - 180) <= float(angle_window_deg))
    ii = ii[keep]; jj = jj[keep]
    if ii.size == 0:
        raise RuntimeError("角度筛选后无候选对，请放宽 angle_window_deg。")

    # 投票得到候选对应关系：图像点索引 -> 星表点索引
    img_votes = np.hstack([ImagCombT[ii, 0], ImagCombT[ii, 1]])
    cat_votes = np.hstack([CatCombT[jj, 0], CatCombT[jj, 1]])
    bucket = defaultdict(list)
    for a, b in zip(img_votes, cat_votes):
        bucket[a].append(b)
    I = []
    C = []
    for key, vals in bucket.items():
        value, cnt = Counter(vals).most_common(1)[0]
        if cnt > int(min_votes):
            I.append(key); C.append(value)
    I = np.asarray(I, int); C = np.asarray(C, int)
    if I.size < 2:
        raise RuntimeError("有效投票不足以解 4 常数模型，请放宽阈值或提升 S/N。")

    # 选投影中心（更稳健：用候选对应的星表坐标的中位数）
    ra0 = float(np.median(RAc1[C]))
    dec0 = float(np.median(DECc1[C]))

    # 初解模型
    Cx1, Cy1 = celestial_coordinate_to_tangential_plane(RAc1[C], DECc1[C], ra0, dec0)
    dp0 = PlateModel_4Const(Xi[:len(Xi)][I], Yi[:len(Yi)][I], Cx1, Cy1)

    # 把全体星表投影到切平面
    Cx_all, Cy_all = celestial_coordinate_to_tangential_plane(RAc, DECc, ra0, dec0)

    # 图像点映射到切平面，做最近邻分配
    I2C_X, I2C_Y = apply_plate_forward(Xi, Yi, dp0)
    # 用向量化计算最近邻（也可用 KDTree）
    idx_cat_nn = np.argmin((I2C_X[:, None] - Cx_all[None, :])**2 +
                           (I2C_Y[:, None] - Cy_all[None, :])**2, axis=1)

    # 迭代剔除
    all_img_indices = np.arange(n_img)  # 初始：全部图像星的索引
    kept = all_img_indices.copy()       # 初始保留所有星
    max_iter = 10
    for _ in range(max_iter):
        Xc_sel = Cx_all[idx_cat_nn][kept]
        Yc_sel = Cy_all[idx_cat_nn][kept]
        dp = PlateModel_4Const(Xi[kept], Yi[kept], Xc_sel, Yc_sel)
        
        # 计算残差（弧度→角秒）
        i2cx, i2cy = apply_plate_forward(Xi[kept], Yi[kept], dp)
        resid_rad = np.hypot(i2cx - Xc_sel, i2cy - Yc_sel)
        resid_arcsec = resid_rad * 206265.0
        
        # 标记删除的星（残差>1角秒）
        out_mask = resid_arcsec > 1.0  # 删除掩码
        if not np.any(out_mask) or (kept.size - np.count_nonzero(out_mask)) < 5:
            break
        kept = kept[~out_mask]  # 更新保留列表

    # 最终参数与残差
    Xc_sel = Cx_all[idx_cat_nn][kept]
    Yc_sel = Cy_all[idx_cat_nn][kept]
    dp_final = PlateModel_4Const(Xi[kept], Yi[kept], Xc_sel, Yc_sel)
    i2cx, i2cy = apply_plate_forward(Xi[kept], Yi[kept], dp_final)
    resid_rad = np.hypot(i2cx - Xc_sel, i2cy - Yc_sel)
    resid_arcsec = resid_rad * 206265.0
    rms_arcsec = np.sqrt(np.mean(resid_arcsec**2))
    p68_arcsec = np.percentile(resid_arcsec, 68.27)
    
    if verbose:
        print(f"匹配数量: {kept.size}/{n_img}; 精度: RMS={rms_arcsec:.3f}\"  P68={p68_arcsec:.3f}\"")

    kept_mask = np.isin(all_img_indices, kept)  # 保留的掩码（True=保留，False=删除）
    deleted_idx = all_img_indices[~kept_mask]   # 被删除的图像星索引
    deleted_stars_info = pd.DataFrame({
        'Image_Index': deleted_idx,          # 被删除星在原始图像数据中的索引
        'Xcentroid': Xi[deleted_idx],        # 被删除星的X坐标
        'Ycentroid': Yi[deleted_idx],        # 被删除星的Y坐标
        'Flux': Hi[deleted_idx],             # 被删除星的通量（亮度）
        'Matched_Catalog_SourceID': SID[idx_cat_nn[deleted_idx]],  # 匹配的星表ID（仅参考）
        'Matched_RA': RAc[idx_cat_nn[deleted_idx]],                # 匹配星的赤经
        'Matched_DEC': DECc[idx_cat_nn[deleted_idx]]               # 匹配星的赤纬
    }) if deleted_idx.size > 0 else pd.DataFrame()  # 若未删除则返回空DataFrame
    
    
    # 生成结果表（仅保留匹配成功的行）
    TableMatch = pd.DataFrame({
        'SourceID': SID[idx_cat_nn][kept],
        'X': Xi[kept],
        'Y': Yi[kept],
        'RA': RAc[idx_cat_nn][kept],
        'DEC': DECc[idx_cat_nn][kept],
        'vMag': Magc[idx_cat_nn][kept],
        'H': Hi[kept]
    })

    extras = dict(
        dp=dp_final,              # 四常数模型参数
        ra0=ra0, dec0=dec0,       # 投影中心（赤经、赤纬）
        kept_idx=kept,            # 最终保留的图像星索引
        deleted_idx=deleted_idx,  # 新增：被删除的图像星索引（数组）
        deleted_stars_info=deleted_stars_info,  # 新增：被删除星的详细信息（DataFrame）
        cat_idx=idx_cat_nn,       # 图像星到星表的匹配索引（全体）
        resid_arcsec=resid_arcsec,# 保留星的残差（角秒）
        rms_arcsec=rms_arcsec,    # 匹配精度（RMS）
        p68_arcsec=p68_arcsec     # 匹配精度（68分位数）
    )
    return TableMatch, extras