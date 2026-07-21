"""
第六阶段 任务2b：结构特征 ↔ 跃迁势垒 关联分析
输入：protein_struct_features 表（task2a产出） + protein_analysis 表（势垒数据）
输出：关联分析结果 JSON + 控制台报告
"""

import sqlite3
import re
import numpy as np
from scipy import stats
from datetime import datetime
import json

# ========== 配置 ==========
DB_PATH = r"C:\Users\byd13\Desktop\BIO_Data\protein_database.db"
OUTPUT_PATH = r"C:\Users\byd13\Desktop\BIO_Data\phase6_task2b_results.json"

# 功能家族分类规则（与全局一致）
FAMILY_RULES = [
    ('enzyme', r'(oxidoreductase|hydrolase|transferase|lyase|isomerase|ligase|\benzyme\b|protease|kinase|polymerase)'),
    ('nucleic_acid_binding', r'(dna|rna|nucleic|helicase|nuclease|ribosome)'),
    ('antibody_immune', r'(antibody|immunoglobulin|immune|antigen|MHC|T-cell|B-cell)'),
    ('viral_protein', r'(viral|virus|capsid|envelope|phage)'),
    ('membrane_protein', r'(membrane|transmembrane|integral membrane)'),
    ('transport_protein', r'(transport|transporter|channel|pore|carrier)'),
    ('signaling', r'(signal|signaling|receptor|G-protein|kinase\b)'),
    ('toxin_defense', r'(toxin|defense|antimicrobial|venom)'),
    ('chaperone', r'(chaperone|heat shock|Hsp|chaperonin)'),
    ('structural_protein', r'(structural|collagen|keratin|actin|myosin|tubulin)'),
]

def classify_family(title, keywords):
    text = f"{title} {keywords}".lower()
    for family, pattern in FAMILY_RULES:
        if re.search(pattern, text):
            return family
    return 'unclassified'


def detect_barrier_column(cursor):
    """自动检测势垒字段名"""
    cursor.execute("PRAGMA table_info(protein_analysis)")
    columns = [row[1] for row in cursor.fetchall()]
    
    # 优先级匹配
    candidates = []
    for col in columns:
        cl = col.lower()
        if 'barrier' in cl and 'a3' in cl:
            candidates.insert(0, col)  # 最高优先级
        elif 'barrier' in cl:
            candidates.append(col)
        elif 'transition' in cl and 'kT' in col:
            candidates.append(col)
    
    if candidates:
        return candidates[0], columns
    
    # 找不到时列出所有动力学相关候选
    kinetic_cols = [c for c in columns if any(k in c.lower() for k in 
                    ['barrier', 'kramer', 'transition', 'free_energy', 'topology', 'basin'])]
    return None, kinetic_cols


def partial_corr(x, y, z):
    """控制z后的一阶偏相关系数"""
    rxz = np.corrcoef(x, z)[0, 1]
    ryz = np.corrcoef(y, z)[0, 1]
    rxy = np.corrcoef(x, y)[0, 1]
    denom = np.sqrt((1 - rxz**2) * (1 - ryz**2))
    if denom == 0:
        return 0.0
    return (rxy - rxz * ryz) / denom


def eta_squared(groups, values):
    """ANOVA eta-squared 效应量"""
    grand_mean = np.mean(values)
    ss_between = sum(len(g) * (np.mean(g) - grand_mean)**2 for g in groups if len(g) > 0)
    ss_total = sum((v - grand_mean)**2 for v in values)
    return ss_between / ss_total if ss_total > 0 else 0.0

def calc_vif(X):
    """方差膨胀因子 VIF，检测多重共线性"""
    n_feat = X.shape[1]
    vifs = []
    for i in range(n_feat):
        y_i = X[:, i]
        X_others = np.delete(X, i, axis=1)
        X_others_int = np.column_stack([np.ones(len(X_others)), X_others])
        beta_i = np.linalg.lstsq(X_others_int, y_i, rcond=None)[0]
        y_pred_i = X_others_int @ beta_i
        ss_res = np.sum((y_i - y_pred_i)**2)
        ss_tot = np.sum((y_i - np.mean(y_i))**2)
        r2_i = 1 - ss_res / ss_tot
        vif = 1.0 / (1.0 - r2_i) if r2_i < 0.9999 else float('inf')
        vifs.append(vif)
    return vifs


def main():
    print("=" * 70)
    print("第六阶段 任务2b：结构特征-势垒关联分析")
    print("=" * 70)
    
    conn = sqlite3.connect(DB_PATH)
    cursor = conn.cursor()
    
    # 1. 检测势垒字段
    barrier_col, all_cols = detect_barrier_column(cursor)
    
    if barrier_col is None:
        print("\n⚠️  未检测到标准势垒字段")
        print(f"候选动力学相关列：{all_cols if all_cols else '(无)'}")
        print("\n请确认：跃迁嵌入数据是否已写入 protein_analysis 表？")
        print("如果势垒数据在其他表或字段名不同，请告知后重跑。")
        conn.close()
        return
    
    print(f"\n检测到势垒字段: {barrier_col}")
    
    # 2. 加载数据
    print("\n加载数据...")
    cursor.execute(f"""
        SELECT 
          sf.pdb_id,
          sf.hydrophobic_fraction,
          sf.aromatic_fraction,
          sf.hbond_backbone_density,
          sf.disulfide_density,
          sf.residue_count_db,
          sf.truncated,
          pa.{barrier_col} as barrier,
          pa.free_energy_level_kT,
          pa.tau3_modulation_index,
          pa.atom_packing_norm,
          pa.atom_geo_order_raw,
          pa.atom_bond_tension_median_norm,
          pa.experimental_method_single as method,
          pa.title,
          pa.keywords
        FROM protein_struct_features sf
        JOIN protein_analysis pa ON sf.pdb_id = pa.pdb_id
        WHERE sf.calc_status = 'done'
          AND sf.truncated = 0
          AND pa.{barrier_col} IS NOT NULL
          AND pa.atom_packing_confidence = 'high'
          AND pa.atom_bond_confidence = 'high'
          AND pa.atom_geo_confidence = 'high'
    """)
    
    rows = cursor.fetchall()
    col_names = [d[0] for d in cursor.description]
    
    print(f"有效样本数：{len(rows):,}")
    
    # 转数组
    data = {name: [] for name in col_names}
    for row in rows:
        for i, name in enumerate(col_names):
            data[name].append(row[i])
    
    for k in data:
        if k not in ('pdb_id', 'method', 'title', 'keywords'):
            data[k] = np.array(data[k], dtype=np.float64)
    
    log_res = np.log10(data['residue_count_db'])
    
    # 3. 模块一：单特征相关
    print("\n" + "=" * 70)
    print("模块一：单特征与势垒的相关性")
    print("=" * 70)
    
    features = [
        ('hydrophobic_fraction', '疏水残基占比'),
        ('aromatic_fraction', '芳香残基占比'),
        ('hbond_backbone_density', '主链氢键密度'),
        ('disulfide_density', '二硫键密度'),
        ('atom_packing_norm', '堆积密度μ'),
        ('atom_geo_order_raw', '几何有序度Δ'),
        ('atom_bond_tension_median_norm', '键能张力τ'),
    ]
    
    corr_results = {}
    print(f"\n{'特征':<20} {'Pearson r':>10} {'Spearman ρ':>12} {'偏相关(控尺寸)':>14}")
    print("-" * 60)
    
    for feat_key, feat_name in features:
        if feat_key not in data or data[feat_key] is None or len(data[feat_key]) == 0:
            continue
        
        x = data[feat_key]
        y = data['barrier']
        
        # 过滤NaN
        mask = ~np.isnan(x) & ~np.isnan(y)
        x_clean = x[mask]
        y_clean = y[mask]
        z_clean = log_res[mask]
        
        if len(x_clean) < 100:
            continue
        
        pearson_r, _ = stats.pearsonr(x_clean, y_clean)
        spearman_r, _ = stats.spearmanr(x_clean, y_clean)
        pcorr = partial_corr(x_clean, y_clean, z_clean)
        
        corr_results[feat_key] = {
            'name': feat_name,
            'pearson_r': float(pearson_r),
            'spearman_rho': float(spearman_r),
            'partial_r_size_controlled': float(pcorr),
            'n_samples': int(len(x_clean)),
        }
        
        print(f"{feat_name:<20} {pearson_r:>10.4f} {spearman_r:>12.4f} {pcorr:>14.4f}")
    
    # 尺寸本身的相关
    r_size, _ = stats.pearsonr(log_res, data['barrier'])
    rho_size, _ = stats.spearmanr(data['residue_count_db'], data['barrier'])
    print(f"\n{'残基数(尺寸)':<20} {r_size:>10.4f} {rho_size:>12.4f} {'(基准)':>14}")
    print(f"\n结论：尺寸是势垒的主导结构因子（r={r_size:.4f}）")
    
    # 4. 模块二：多变量联合预测
    print("\n" + "=" * 70)
    print("模块二：多变量联合预测势垒（R²分解）")
    print("=" * 70)
    
    # 构建特征矩阵
    feat_matrix = []
    feat_labels = []
    
    for feat_key, feat_name in features:
        if feat_key in data and len(data[feat_key]) > 0:
            feat_matrix.append(data[feat_key])
            feat_labels.append(feat_name)
    
    feat_matrix.append(log_res)
    feat_labels.append('log残基数')
    
    X = np.column_stack(feat_matrix)
    y = data['barrier']
    
    # 过滤NaN
    valid_mask = ~np.any(np.isnan(X), axis=1) & ~np.isnan(y)
    X_valid = X[valid_mask]
    y_valid = y[valid_mask]
    
    n_feat = X_valid.shape[1]
    
    # 加截距项（全1列）
    X_with_int = np.column_stack([np.ones(len(X_valid)), X_valid])
    
    # 全模型 R²（带截距）
    beta_full = np.linalg.lstsq(X_with_int, y_valid, rcond=None)[0]
    intercept = beta_full[0]
    beta_coef = beta_full[1:]
    y_pred = X_with_int @ beta_full
    ss_res = np.sum((y_valid - y_pred)**2)
    ss_tot = np.sum((y_valid - np.mean(y_valid))**2)
    r2_full = 1 - ss_res / ss_tot
    
    print(f"\n全模型（{n_feat}特征+截距）R² = {r2_full:.4f}")
    print(f"截距 = {intercept:.4f} kT")
    
    # 消融实验：逐个特征去掉看ΔR²（每个子模型都带截距）
    print(f"\n特征消融 ΔR²（边际贡献，各子模型均带截距）：")
    print(f"{'特征':<20} {'去掉后R²':>10} {'ΔR²':>10} {'相对贡献':>10}")
    print("-" * 55)
    
    ablation = {}
    for i, label in enumerate(feat_labels):
        # 删除第i个特征（注意截距在第0列，特征从第1列开始）
        X_abl = np.delete(X_with_int, i + 1, axis=1)
        beta_abl = np.linalg.lstsq(X_abl, y_valid, rcond=None)[0]
        y_pred_abl = X_abl @ beta_abl
        ss_res_abl = np.sum((y_valid - y_pred_abl)**2)
        r2_abl = 1 - ss_res_abl / ss_tot
        delta_r2 = r2_full - r2_abl
        ablation[label] = {'r2_removed': float(r2_abl), 'delta_r2': float(delta_r2)}
        print(f"{label:<20} {r2_abl:>10.4f} {delta_r2:>10.4f} {delta_r2/r2_full*100:>9.1f}%")
    
    # 标准化系数（先标准化，再无截距拟合 = 标准化系数）
    X_std = (X_valid - X_valid.mean(axis=0)) / X_valid.std(axis=0)
    y_std = (y_valid - y_valid.mean()) / y_valid.std()
    beta_std = np.linalg.lstsq(X_std, y_std, rcond=None)[0]
    
    print(f"\n标准化回归系数（按绝对值排序）：")
    sorted_idx = np.argsort(-np.abs(beta_std))
    for idx in sorted_idx:
        print(f"  {feat_labels[idx]:<20} β = {beta_std[idx]:+.4f}")
    
    # 多重共线性 VIF
    vifs = calc_vif(X_valid)
    print(f"\n多重共线性诊断（VIF，>10需警惕）：")
    vif_sorted = sorted(zip(feat_labels, vifs), key=lambda x: -x[1])
    for label, vif in vif_sorted:
        print(f"  {label:<20} VIF = {vif:.2f}")
    
    # 5. 模块三：方法学分层验证
    print("\n" + "=" * 70)
    print("模块三：方法学分层验证（剥离NMR混杂）")
    print("=" * 70)
    
    methods = {}
    for i, m in enumerate(data['method']):
        if m not in methods:
            methods[m] = []
        methods[m].append(i)
    
    print(f"\n各方法样本量：")
    for m, idxs in methods.items():
        print(f"  {m}: {len(idxs):,}")
    
    # X-ray only 相关
    xray_key = None
    for m in methods:
        if 'x-ray' in m.lower() or 'xray' in m.lower():
            xray_key = m
            break
    
    if xray_key:
        xray_idx = methods[xray_key]
        print(f"\nX-ray-only 子集（n={len(xray_idx):,}）特征-势垒相关：")
        print(f"{'特征':<20} {'Pearson r':>10} {'全库r':>10} {'差值':>10}")
        print("-" * 55)
        
        xray_results = {}
        for feat_key, feat_name in features:
            if feat_key not in data:
                continue
            x = data[feat_key][xray_idx]
            y = data['barrier'][xray_idx]
            mask = ~np.isnan(x) & ~np.isnan(y)
            if mask.sum() < 100:
                continue
            r_xray, _ = stats.pearsonr(x[mask], y[mask])
            r_full = corr_results.get(feat_key, {}).get('pearson_r', 0)
            xray_results[feat_key] = float(r_xray)
            print(f"{feat_name:<20} {r_xray:>10.4f} {r_full:>10.4f} {r_xray-r_full:>+10.4f}")
    
    # NMR only 相关
    nmr_key = None
    for m in methods:
        if 'nmr' in m.lower():
            nmr_key = m
            break
    
    if nmr_key:
        nmr_idx = methods[nmr_key]
        print(f"\nNMR-only 子集（n={len(nmr_idx):,}）特征-势垒相关：")
        print(f"{'特征':<20} {'Pearson r':>10} {'全库r':>10} {'差值':>10}")
        print("-" * 55)
        
        nmr_results = {}
        for feat_key, feat_name in features:
            if feat_key not in data:
                continue
            x = data[feat_key][nmr_idx]
            y = data['barrier'][nmr_idx]
            mask = ~np.isnan(x) & ~np.isnan(y)
            if mask.sum() < 50:
                continue
            r_nmr, _ = stats.pearsonr(x[mask], y[mask])
            r_full = corr_results.get(feat_key, {}).get('pearson_r', 0)
            nmr_results[feat_key] = float(r_nmr)
            print(f"{feat_name:<20} {r_nmr:>10.4f} {r_full:>10.4f} {r_nmr-r_full:>+10.4f}")
    
    # 6. 模块四：家族分层ANOVA
    print("\n" + "=" * 70)
    print("模块四：功能家族的势垒差异（η²效应量）")
    print("=" * 70)
    
    families = {}
    for i in range(len(rows)):
        title = data['title'][i] or ''
        keywords = data['keywords'][i] or ''
        fam = classify_family(title, keywords)
        if fam != 'unclassified':
            if fam not in families:
                families[fam] = []
            families[fam].append(data['barrier'][i])
    
    # 只保留样本量足够的家族
    families = {k: v for k, v in families.items() if len(v) >= 100}
    
    if families:
        barrier_groups = list(families.values())
        eta2 = eta_squared(barrier_groups, np.concatenate(barrier_groups))
        
        print(f"\n势垒家族差异 η² = {eta2:.4f}（{len(families)}个功能家族）")
        print(f"\n各家族势垒均值（kT）：")
        
        family_means = []
        for fam, vals in families.items():
            family_means.append((fam, np.mean(vals), len(vals)))
        family_means.sort(key=lambda x: x[1])
        
        for fam, mean_val, n in family_means:
            print(f"  {fam:<25} {mean_val:>8.3f} kT  (n={n:,})")
        
        print(f"\n极差：{family_means[-1][1] - family_means[0][1]:.3f} kT")
    else:
        print("\n有效家族样本不足，跳过")
    
    # 7. 汇总输出
    results = {
        'analysis_timestamp': datetime.now().isoformat(),
        'n_total_samples': len(rows),
        'barrier_column': barrier_col,
        'module1_single_correlation': corr_results,
        'size_correlation': {'pearson_log': float(r_size), 'spearman_raw': float(rho_size)},
        'module2_multivariate': {
            'model_spec': 'OLS with intercept',
            'r2_full_model': float(r2_full),
            'intercept_kT': float(intercept),
            'n_features': n_feat,
            'n_samples': int(len(y_valid)),
            'feature_labels': feat_labels,
            'raw_coefficients': [float(b) for b in beta_coef],
            'standardized_beta': [float(b) for b in beta_std],
            'vif': {label: float(v) for label, v in zip(feat_labels, vifs)},
            'ablation': ablation,
        },
        'module3_xray_only': xray_results if xray_key else None,
        'module3_nmr_only': nmr_results if nmr_key else None,
        'module4_family_eta2': float(eta2) if families else None,
        'family_means': {f: float(m) for f, m, _ in family_means} if families else None,
    }
    
    with open(OUTPUT_PATH, 'w', encoding='utf-8') as f:
        json.dump(results, f, indent=2, ensure_ascii=False)
    
    print(f"\n{'='*70}")
    print(f"分析完成！结果已保存：{OUTPUT_PATH}")
    print(f"有效样本：{len(rows):,}")
    print(f"全模型R²：{r2_full:.4f}")
    print(f"尺寸贡献占比：{ablation.get('log残基数', {}).get('delta_r2', 0)/r2_full*100:.1f}%")
    
    conn.close()


if __name__ == '__main__':
    main()