#!/usr/bin/env python3
"""
GTEx Gene Expression Analysis: Liver vs Brain
Author: Pramod Mayigowda
Date: 2025-11-07

Description:
  Downloads GTEx v8 TPM and sample metadata, filters low-expressed genes,
  performs differential expression (t-test + fold change) between Liver
  and Brain (Frontal Cortex BA9), and generates volcano plot + heatmap.

Usage:
  1. Save this file as `gtex_analysis.py`
  2. Open terminal and run:
       python gtex_analysis.py
  3. Output: CSV of DE genes, volcano.png, heatmap.png

Requirements:
  - Python 3.8+
  - pip install pandas numpy scanpy matplotlib seaborn scipy
"""

import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import ttest_ind
import warnings
warnings.filterwarnings("ignore")

# -------------------------------
# Configuration
# -------------------------------
AUTHOR = "Pramod Mayigowda"
TPM_URL = "https://storage.googleapis.com/gtex_analysis_v8/rna_seq_data/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
META_URL = "https://storage.googleapis.com/gtex_analysis_v8/annotations/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"

TPM_FILE = "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
META_FILE = "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"

OUTPUT_CSV = "GTEx_Liver_vs_Brain_DE_python.csv"
VOLCANO_PNG = "volcano_liver_vs_brain_python.png"
HEATMAP_PNG = "heatmap_top50_python.png"

print(f"=== GTEx Analysis Started ===\nAuthor: {AUTHOR}\n")

# -------------------------------
# 1. Download data
# -------------------------------
print("Downloading GTEx v8 TPM matrix and metadata...")
for url, fname in [(TPM_URL, TPM_FILE), (META_URL, META_FILE)]:
    if not os.path.exists(fname):
        os.system(f"wget {url} -O {fname} -q")
        print(f"  Downloaded: {fname}")
    else:
        print(f"  Using cached: {fname}")

# -------------------------------
# 2. Load TPM (GCT format: skip 2 rows)
# -------------------------------
print("Loading TPM matrix...")
tpm = pd.read_csv(TPM_FILE, sep='\t', skiprows=2, index_col=0)
tpm = tpm.drop(columns=['Description'])
tpm.index.name = 'gene_id'
tpm = tpm.dropna()

# Load metadata
print("Loading sample metadata...")
meta = pd.read_csv(META_FILE, sep='\t')
meta = meta.set_index('SAMPID')

# -------------------------------
# 3. Subset: Liver & Brain (BA9)
# -------------------------------
liver_samples = meta[meta['SMTSD'] == 'Liver'].index
brain_samples = meta[meta['SMTSD'] == 'Brain - Frontal Cortex (BA9)'].index

if len(liver_samples) == 0 or len(brain_samples) == 0:
    raise ValueError("Not enough samples in Liver or Brain. Check tissue names.")

samples_use = liver_samples.union(brain_samples)
expr = tpm[samples_use].copy()

# -------------------------------
# 4. Filter low-expressed genes
# -------------------------------
keep = (expr > 1).sum(axis=1) >= 0.1 * expr.shape[1]
expr_filt = expr[keep]
print(f"Filtered to {expr_filt.shape[0]} genes (TPM > 1 in >=10% samples)")

# Log2 transform
expr_log = np.log2(expr_filt + 1)

# -------------------------------
# 5. Differential Expression
# -------------------------------
print("Running differential expression (Welch's t-test)...")
results = []
for gene in expr_log.index:
    liver_vals = expr_log.loc[gene, liver_samples]
    brain_vals = expr_log.loc[gene, brain_samples]
    
    fc = liver_vals.mean() - brain_vals.mean()
    pval = ttest_ind(liver_vals, brain_vals, equal_var=False).pvalue
    
    results.append({
        'gene': gene,
        'logFC': fc,
        'P.Value': pval
    })

de_df = pd.DataFrame(results)
de_df['adj.P.Val'] = de_df['P.Value'] * len(de_df)
de_df['adj.P.Val'] = de_df['adj.P.Val'].clip(upper=1.0)
de_df['significant'] = (de_df['adj.P.Val'] < 0.05) & (abs(de_df['logFC']) > 1)

print(f"Found {de_df['significant'].sum()} DE genes (Bonferroni <0.05, |logFC|>1)")

# -------------------------------
# 6. Save results
# -------------------------------
de_df.to_csv(OUTPUT_CSV, index=False)
print(f"DE results saved to: {OUTPUT_CSV}")

# -------------------------------
# 7. Volcano Plot
# -------------------------------
plt.figure(figsize=(8, 6))
sns.scatterplot(
    data=de_df,
    x='logFC', y=-np.log10(de_df['P.Value']),
    hue='significant', palette={False: 'lightgray', True: '#e74c3c'},
    s=50, edgecolor='black', linewidth=0.3, alpha=0.8
)
plt.axhline(-np.log10(0.05), color='blue', linestyle='--', linewidth=1)
plt.axvline(1, color='blue', linestyle='--', linewidth=1)
plt.axvline(-1, color='blue', linestyle='--', linewidth=1)
plt.title(f"GTEx: Liver vs Brain (BA9) - Differential Expression\nAuthor: {AUTHOR}")
plt.xlabel("log2 Fold Change (Liver / Brain)")
plt.ylabel("-log10 P-value")
plt.legend(title="Significant", loc="upper right")
plt.tight_layout()
plt.savefig(VOLCANO_PNG, dpi=300)
plt.close()
print(f"Volcano plot saved to: {VOLCANO_PNG}")

# -------------------------------
# 8. Heatmap of top 50 DE genes
# -------------------------------
top50 = de_df.nsmallest(50, 'P.Value')
expr_top = expr_log.loc[top50['gene']]

# Z-score normalization per gene
expr_z = expr_top.sub(expr_top.mean(axis=1), axis=0).div(expr_top.std(axis=1), axis=0)

# Annotation
anno_df = pd.DataFrame({
    'Tissue': ['Liver'] * len(liver_samples) + ['Brain'] * len(brain_samples)
}, index=expr_z.columns)

plt.figure(figsize=(10, 8))
sns.heatmap(
    expr_z,
    cmap="RdBu_r",
    center=0,
    yticklabels=top50['gene'].values,
    xticklabels=False,
    cbar_kws={'label': 'Z-score'},
    annot=False
)
plt.title(f"Top 50 DE Genes: Liver vs Brain\nAuthor: {AUTHOR}")
plt.ylabel("Genes")
plt.tight_layout()
plt.savefig(HEATMAP_PNG, dpi=300)
plt.close()
print(f"Heatmap saved to: {HEATMAP_PNG}")

print("\n=== Analysis Complete ===")
print(f"Outputs:\n  - {OUTPUT_CSV}\n  - {VOLCANO_PNG}\n  - {HEATMAP_PNG}")