import sys
sys.stderr = open(snakemake.log[0], 'w')
sys.stdout = sys.stderr

import numpy as np
import pandas as pd
import scanpy as sc

PROG_EKSPRESJI = snakemake.params.threshold
MIN_KOMOREK    = snakemake.params.min_cells

adata = sc.read_h5ad(snakemake.input[0])


def jaccard_index(set1, set2):
    '''Indeks Jaccarda dwóch zbiorów, wartość z przedziału [0, 1].'''
    union = len(set1 | set2)
    return len(set1 & set2) / union if union != 0 else 0.0


def get_active_genes(adata_sub, warunek):
    '''Zbiór genów aktywnych (średnia ekspresja > próg) w danym warunku.'''
    cells = adata_sub[adata_sub.obs['warunek'] == warunek]
    if cells.n_obs < 5:
        return set()
    mean_expr = np.asarray(cells.X.mean(axis=0)).flatten()
    return set(cells.var_names[mean_expr > PROG_EKSPRESJI])


wyniki_jaccard = []
for typ in adata.obs['cell_type'].unique():
    adata_sub = adata[adata.obs['cell_type'] == typ]

    if adata_sub.n_obs < MIN_KOMOREK:
        continue

    for status, etykieta in [('stim', 'Stim (1G vs uG)'),
                             ('unstim', 'Unstim (1G vs uG)')]:
        geny_1G = get_active_genes(adata_sub, f'1G_{status}')
        geny_uG = get_active_genes(adata_sub, f'uG_{status}')
        if geny_1G and geny_uG:
            j = jaccard_index(geny_1G, geny_uG)
            wyniki_jaccard.append({'Typ_komórki': typ,
                                   'Porównanie': etykieta,
                                   'Jaccard': j,
                                   'Zmienność': 1 - j})

df = pd.DataFrame(wyniki_jaccard,
                  columns=['Typ_komórki', 'Porównanie', 'Jaccard', 'Zmienność'])
df = df.sort_values('Zmienność', ascending=False)
df.to_csv(snakemake.output[0], index=False)

print('Populacje o najwyższej zmienności:')
print(df.round(3).head(20).to_string(index=False))
