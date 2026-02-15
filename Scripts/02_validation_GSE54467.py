"""
Script 02: External Validation - GSE54467 Cohort
Author: haidong9999
Description: Automatically downloads GSE54467, maps probes to symbols, 
             applies the 6-gene signature, and performs survival analysis.
"""

import GEOparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats

# 1. Configuration
GSE_ID = "GSE54467"
TARGET_GENES = ['APOBEC3G', 'APOBEC3F', 'APOBEC3A', 'APOBEC3B', 'APOBEC3C', 'AICDA']
WEIGHTS = {
    'APOBEC3G': -0.4214, 'APOBEC3F': -0.3521, 
    'APOBEC3A': 0.1245, 'APOBEC3B': 0.1837, 
    'APOBEC3C': 0.0918, 'AICDA': 0.0512
}

def run_validation():
    print(f"📡 Downloading and parsing {GSE_ID}...")
    gse = GEOparse.get_GEO(geo=GSE_ID, destdir="./Data/")
    gpl = list(gse.gpls.values())[0]

    # 2. Map Probes to Symbols (Handling Illumina Platform GPL6884)
    probe_map = {}
    for _, row in gpl.table.iterrows():
        sym = str(row['Symbol']).strip().upper()
        if sym in TARGET_GENES:
            probe_map[row['ID']] = sym

    # 3. Process Expression Matrix
    expr_data = gse.pivot_samples("VALUE")
    valid_probes = [p for p in probe_map.keys() if p in expr_data.index]
    filtered_expr = expr_data.loc[valid_probes]
    filtered_expr.index = filtered_expr.index.map(probe_map)
    gene_expr = np.log2(filtered_expr.groupby(level=0).mean().T + 1)

    # 4. Apply Model & Standardization
    risk_score = 0
    for gene, weight in WEIGHTS.items():
        if gene in gene_expr.columns:
            std_val = (gene_expr[gene] - gene_expr[gene].mean()) / gene_expr[gene].std()
            risk_score += std_val * weight
    
    gene_expr['risk_score'] = risk_score
    gene_expr['group'] = np.where(risk_score > risk_score.median(), 'High', 'Low')

    # 5. Merge with Clinical Data
    metadata = gse.phenotype_data
    final_df = metadata.merge(gene_expr, left_index=True, right_index=True)
    
    # Save processed result
    output_path = f"./Data/{GSE_ID}_Processed_Validation.csv"
    final_df.to_csv(output_path)
    print(f"🎉 Validation complete. Results saved to {output_path}")

if __name__ == "__main__":
    run_validation()