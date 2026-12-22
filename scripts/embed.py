'''
5 embed: graf sąsiedztwa (KNN) na składowych PCA, UMAP oraz kolumna
'warunek' (np. uG_stim). Rysuje UMAP z typami komórek (bez i z etykietami).
Kod z notebooków 1_data_and_filtration.ipynb (ostatnia komórka)
i 2_umap_analisys.ipynb (sekcja 6).
'''

import sys
sys.stderr = open(snakemake.log[0], 'w')
sys.stdout = sys.stderr

import scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

p = snakemake.params
adata = sc.read_h5ad(snakemake.input[0])

sc.pp.neighbors(adata, n_neighbors=p.n_neighbors, n_pcs=p.n_pcs,
                use_rep='X_pca')
sc.tl.umap(adata)

adata.obs['warunek'] = (adata.obs['gravity'].astype(str) + '_' +
                        adata.obs['stimulation'].astype(str))

# UMAP bez etykiet
sc.pl.umap(adata, color='cell_type', title='UMAP',
           legend_loc=None, show=False)
plt.savefig(snakemake.output.umap, dpi=300, bbox_inches='tight')
plt.close()

# UMAP z typami komórek: etykiety nie na wykresie (przy kilkudziesięciu
# typach nachodzą na siebie), tylko w legendzie pod wykresem kolor -> typ
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.umap(adata, color='cell_type', title='UMAP – typy komórek',
           legend_loc=None, ax=ax, show=False)

typy = adata.obs['cell_type'].cat.categories
kolory = adata.uns['cell_type_colors']
liczby = adata.obs['cell_type'].value_counts()
uchwyty = [Line2D([0], [0], marker='o', linestyle='', markersize=7,
                  markerfacecolor=kolor, markeredgecolor='none',
                  label=f'{typ} ({liczby[typ]})')
           for typ, kolor in zip(typy, kolory)]
ax.legend(handles=uchwyty, loc='upper center',
          bbox_to_anchor=(0.5, -0.04), ncol=3, fontsize=8,
          frameon=False, handletextpad=0.3, columnspacing=1.5)
plt.savefig(snakemake.output.umap_lab, dpi=300, bbox_inches='tight')
plt.close()

# Zapis po narysowaniu, aby w pliku zostały kolory typów komórek
# (adata.uns['cell_type_colors']) używane w kolejnych etapach
adata.write_h5ad(snakemake.output.h5ad)
