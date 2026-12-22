import sys
sys.stderr = open(snakemake.log[0], 'w')
sys.stdout = sys.stderr

import math
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = snakemake.output
adata = sc.read_h5ad(snakemake.input[0], backed='r')

probki = sorted(adata.obs['sample_id'].unique())
n_kol  = 4
n_wier = math.ceil(len(probki) / n_kol)
fig, axes = plt.subplots(n_wier, n_kol, figsize=(6 * n_kol, 6 * n_wier))
axes = axes.flatten()

typy = adata.obs['cell_type'].astype('category').cat.categories

for i, probka in enumerate(probki):
    wartosci = adata.obs['cell_type'].astype(str).where(
        adata.obs['sample_id'] == probka)
    adata.obs['tmp_plot'] = pd.Categorical(wartosci, categories=typy)
    if 'cell_type_colors' in adata.uns:
        adata.uns['tmp_plot_colors'] = adata.uns['cell_type_colors']
    sc.pl.umap(adata, color='tmp_plot', ax=axes[i], show=False,
               title=probka, size=20, legend_loc='none', na_color='#e8e8e8')

for ax in axes[len(probki):]:
    ax.axis('off')

plt.tight_layout()
plt.savefig(out.split, dpi=300, bbox_inches='tight')
plt.close()

etykiety = {'stim': 'Stymulowane (stim)', 'unstim': 'Niestymulowane (unstim)'}
wyjscia  = {'stim':   (out.stim_png,   out.stim_csv),
            'unstim': (out.unstim_png, out.unstim_csv)}

for status, (png, csv) in wyjscia.items():
    maska  = (adata.obs['stimulation'] == status).values
    df_pca = pd.DataFrame(adata.obsm['X_pca'][maska])
    df_pca['sample_id'] = adata.obs['sample_id'].values[maska].astype(str)


    corr_matrix = df_pca.groupby('sample_id').mean().T.corr()
    corr_matrix.to_csv(csv)

    g = sns.clustermap(corr_matrix, cmap='viridis', figsize=(8, 8),
                       annot=True, fmt='.2f', linewidths=0.5,
                       tree_kws={'linewidths': 1.5})
    g.fig.suptitle(f'Korelacja próbek w przestrzeni PCA - {etykiety[status]}',
                   y=1.05, fontsize=14)
    g.savefig(png, dpi=300, bbox_inches='tight')
    plt.close('all')
    print(f'Zapisano: {png}')
