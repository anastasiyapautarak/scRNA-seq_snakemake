import sys
sys.stderr = open(snakemake.log[0], 'w')
sys.stdout = sys.stderr

import os
import anndata as ad
import scanpy as sc
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p = snakemake.params

pliki  = sorted(snakemake.input)
probki = [os.path.basename(f).replace('.h5ad', '') for f in pliki]
adata  = ad.concat([sc.read_h5ad(f) for f in pliki],
                   label='batch', keys=probki,
                   join='outer', index_unique='-')
print(f'Połączony zbiór: {adata.n_obs} komórek, {adata.n_vars} genów')

sc.pp.normalize_total(adata, target_sum=p.target_sum)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, min_mean=p.min_mean,
                            max_mean=p.max_mean, min_disp=p.min_disp)
sc.tl.pca(adata, svd_solver='arpack')

var_ratio  = adata.uns['pca']['variance_ratio'] * 100
n_pcs_show = 30
x     = np.arange(1, n_pcs_show + 1)
y     = var_ratio[:n_pcs_show]
y_cum = np.cumsum(var_ratio[:n_pcs_show])

elbow_pc = next((i + 1 for i in range(1, len(y)) if y[i] < 1.0), None)

fig, ax1 = plt.subplots(figsize=(9, 4))
ax1.plot(x, y, marker='o', markersize=4.5, linewidth=1.5,
         color='steelblue', markerfacecolor='white',
         markeredgewidth=1.5, label='wariancja PC [%]')
ax1.set_xlabel('Numer składowej głównej (PC)', fontsize=11)
ax1.set_ylabel('Wariancja wyjaśniana [%]', fontsize=11, color='steelblue')
ax1.tick_params(axis='y', labelcolor='steelblue')
ax1.set_xticks(x)
ax1.set_xticklabels(x, fontsize=8)
ax1.grid(axis='y', linestyle='--', alpha=0.35)
ax1.spines[['top', 'right']].set_visible(False)

ax2 = ax1.twinx()
ax2.plot(x, y_cum, marker='s', markersize=3, linewidth=1,
         color='#888', linestyle='--', alpha=0.7, label='skumulowana [%]')
ax2.set_ylabel('Skumulowana wariancja [%]', fontsize=11, color='#888')
ax2.tick_params(axis='y', labelcolor='#888')
ax2.spines[['top']].set_visible(False)

if elbow_pc:
    ax1.axvline(x=elbow_pc, color='#C04828', linewidth=1.5, linestyle=':',
                alpha=0.85, label=f'łokieć: PC{elbow_pc} (<1%)')
    ax1.annotate(f'PC{elbow_pc}\n({y[elbow_pc-1]:.2f}%)',
                 xy=(elbow_pc, y[elbow_pc-1]),
                 xytext=(elbow_pc + 1.5, y[elbow_pc-1] + 1.5),
                 fontsize=9, color='#C04828',
                 arrowprops=dict(arrowstyle='->', color='#C04828', lw=1.2))
    print(f'Łokieć: PC{elbow_pc}, skumulowana wariancja PC1-{elbow_pc}: '
          f'{y_cum[elbow_pc-1]:.1f}%')

lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax1.legend(lines1 + lines2, labels1 + labels2,
           fontsize=9, loc='upper right', framealpha=0.7)
ax1.set_title('Elbow plot – wybór liczby składowych PCA', fontsize=12)
plt.tight_layout()
plt.savefig(snakemake.output.elbow, dpi=300, bbox_inches='tight')
plt.close()

adata.write_h5ad(snakemake.output.h5ad)
