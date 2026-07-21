import sqlite3
import numpy as np
from scipy import stats
import os

DB_PATH = r"C:\Users\byd13\Desktop\BIO_Data\protein_database.db"

def get_connection():
    return sqlite3.connect(DB_PATH)

def execute_and_print(cursor, query, description):
    print(f"\n{'='*60}")
    print(f" {description} ")
    print(f"{'='*60}")
    cursor.execute(query)
    rows = cursor.fetchall()
    for row in rows:
        print(row)
    print()

def main():
    if not os.path.exists(DB_PATH):
        print(f"数据库文件不存在: {DB_PATH}")
        return

    conn = get_connection()
    cursor = conn.cursor()

    # ================= Table S2 查询 =================
    query_s2 = """
    SELECT 
      CASE 
        WHEN pa.residue_count BETWEEN 100 AND 200 THEN '100-200'
        WHEN pa.residue_count BETWEEN 200 AND 300 THEN '200-300'
        WHEN pa.residue_count BETWEEN 300 AND 500 THEN '300-500'
      END AS size_bin,
      pa.experimental_method_single AS method,
      ROUND(AVG(pa.transition_barrier_to_A3_kT), 4) AS mean_barrier_kT,
      COUNT(*) AS n
    FROM protein_analysis pa
    JOIN protein_struct_features sf ON pa.pdb_id = sf.pdb_id
    WHERE pa.experimental_method_single IN ('X-ray', 'NMR')
      AND pa.residue_count BETWEEN 100 AND 500
      AND pa.atom_packing_confidence = 'high'
      AND pa.atom_bond_confidence = 'high'
      AND pa.atom_geo_confidence = 'high'
      AND sf.calc_status = 'done'
      AND sf.truncated = 0
      AND pa.transition_barrier_to_A3_kT IS NOT NULL
    GROUP BY size_bin, pa.experimental_method_single
    ORDER BY size_bin, method;
    """
    execute_and_print(cursor, query_s2, "Table S2: 同尺寸段 NMR vs X-ray 势垒分布")

    # ================= Table S3 查询 =================
    query_s3 = """
    SELECT 
      pa.experimental_method_single AS method,
      COUNT(*) AS n,
      ROUND(AVG(sf.hydrophobic_fraction), 4) AS mean_hydrophobic,
      ROUND(AVG(sf.aromatic_fraction), 4) AS mean_aromatic,
      ROUND(AVG(sf.hbond_backbone_density), 4) AS mean_hbond,
      ROUND(AVG(sf.disulfide_density), 6) AS mean_disulfide,
      ROUND(AVG(pa.atom_packing_norm), 4) AS mean_packing_mu,
      ROUND(AVG(pa.atom_geo_order_raw), 4) AS mean_geo_delta,
      ROUND(AVG(pa.atom_bond_tension_median_norm), 4) AS mean_bond_tension_tau,
      ROUND(AVG(LOG(pa.residue_count)), 4) AS mean_log_residue
    FROM protein_analysis pa
    JOIN protein_struct_features sf ON pa.pdb_id = sf.pdb_id
    WHERE pa.experimental_method_single IN ('X-ray', 'NMR', 'EM')
      AND pa.atom_packing_confidence = 'high'
      AND pa.atom_bond_confidence = 'high'
      AND pa.atom_geo_confidence = 'high'
      AND sf.calc_status = 'done'
      AND sf.truncated = 0
    GROUP BY pa.experimental_method_single
    ORDER BY 
      CASE pa.experimental_method_single 
        WHEN 'X-ray' THEN 1 
        WHEN 'NMR' THEN 2 
        WHEN 'EM' THEN 3 
      END;
    """
    execute_and_print(cursor, query_s3, "Table S3: 结构特征分布的方法学对比")

    # ================= Table S5 查询（EM子集相关系数） =================
    cursor.execute("""
        SELECT 
          sf.hydrophobic_fraction,
          sf.aromatic_fraction,
          sf.hbond_backbone_density,
          sf.disulfide_density,
          pa.atom_packing_norm,
          pa.atom_geo_order_raw,
          pa.atom_bond_tension_median_norm,
          pa.transition_barrier_to_A3_kT
        FROM protein_analysis pa
        JOIN protein_struct_features sf ON pa.pdb_id = sf.pdb_id
        WHERE pa.experimental_method_single = 'EM'
          AND pa.atom_packing_confidence = 'high'
          AND pa.atom_bond_confidence = 'high'
          AND pa.atom_geo_confidence = 'high'
          AND sf.calc_status = 'done'
          AND sf.truncated = 0
          AND pa.transition_barrier_to_A3_kT IS NOT NULL
    """)
    em_data = cursor.fetchall()
    
    if em_data:
        feature_names = [
            "Hydrophobic fraction",
            "Aromatic fraction",
            "Backbone H-bond density",
            "Disulfide density",
            "Packing density μ",
            "Geometric order Δ",
            "Bond tension τ"
        ]
        
        barrier_idx = 7
        barriers = np.array([row[barrier_idx] for row in em_data])
        
        print(f"{'='*60}")
        print(f" Table S5: EM子集 (n={len(em_data)}) 各特征与势垒的Pearson r ")
        print(f"{'='*60}")
        for i, name in enumerate(feature_names):
            feature_vals = np.array([row[i] for row in em_data])
            valid = ~np.isnan(feature_vals) & ~np.isnan(barriers)
            if valid.sum() > 10:
                r, _ = stats.pearsonr(feature_vals[valid], barriers[valid])
                print(f"  {name:30s}: r = {r:+.4f}")
            else:
                print(f"  {name:30s}: 有效样本不足")
    else:
        print("未找到符合条件的EM结构。")

    conn.close()

if __name__ == "__main__":
    main()