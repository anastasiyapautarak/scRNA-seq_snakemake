
import sys
sys.stderr = open(snakemake.log[0], 'w')
sys.stdout = sys.stderr

import scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

method = snakemake.wildcards.method
res    = float(snakemake.wildcards.res)
klucz  = f'{method}_{res}'

adata = sc.read_h5ad(snakemake.input[0], backed='r')

if method == 'leiden':
    sc.tl.leiden(adata, resolution=res, key_added=klucz)
elif method == 'louvain':
    sc.tl.louvain(adata, resolution=res, key_added=klucz)
else:
    raise ValueError(f'Nieznany algorytm klasteryzacji: {method}')

print(f'{klucz}: {adata.obs[klucz].nunique()} klastrów')

adata.obs[[klucz]].to_csv(snakemake.output.csv)

sc.pl.umap(adata, color=klucz, legend_loc='on data',
           title=f'{method}, rozdzielczość {res}', show=False)
plt.savefig(snakemake.output.png, dpi=150, bbox_inches='tight')
plt.close()
