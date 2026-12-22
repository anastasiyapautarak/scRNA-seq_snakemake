import sys
sys.stderr = open(snakemake.log[0], 'w')
sys.stdout = sys.stderr

import os
import numpy as np
import pandas as pd
import scanpy as sc

top_n     = snakemake.params.top_n
min_cells = snakemake.params.min_cells
katalog   = snakemake.output[0]
os.makedirs(katalog, exist_ok=True)

adata = sc.read_h5ad(snakemake.input[0])
print(f'Wczytano: {adata.n_obs} komórek, {adata.n_vars} genów')


def policz_i_zapisz_statystyki(adata_subset, prefix_nazwy):
    '''Oblicza statystyki per warunek bez ładowania całej gęstej macierzy.'''
    wyniki_dict = {}
    for war in adata_subset.obs['warunek'].unique():
        maska = adata_subset.obs['warunek'].values == war
        X_war = adata_subset.X[maska]


        wyniki_dict[f'srednia_{war}'] = np.asarray(X_war.mean(axis=0)).flatten()

        dense_war = X_war.toarray() if hasattr(X_war, 'toarray') \
                    else np.asarray(X_war)
        wyniki_dict[f'mediana_{war}'] = np.median(dense_war, axis=0)
        del dense_war

    wyniki = pd.DataFrame(wyniki_dict, index=adata_subset.var_names)

    for status in ['stim', 'unstim']:
        kol_1G, kol_uG = f'srednia_1G_{status}', f'srednia_uG_{status}'
        if kol_1G in wyniki.columns and kol_uG in wyniki.columns:
            wyniki[f'roznica_{status}_1G_vs_uG'] = wyniki[kol_1G] - wyniki[kol_uG]
            wyniki[f'abs_roznica_{status}'] = \
                wyniki[f'roznica_{status}_1G_vs_uG'].abs()
            top = wyniki.sort_values(f'abs_roznica_{status}',
                                     ascending=False).head(top_n)
            top.to_csv(f'{katalog}/{prefix_nazwy}_top{top_n}_{status}.csv')


    wyniki.to_csv(f'{katalog}/{prefix_nazwy}_wszystkie_geny.csv')


print('Statystyki globalne...')
policz_i_zapisz_statystyki(adata, 'Globalne')

print('Statystyki dla typów komórek...')
for typ_komorki in adata.obs['cell_type'].unique():
    adata_sub = adata[adata.obs['cell_type'] == typ_komorki]
    if adata_sub.n_obs > min_cells:
        bezpieczna_nazwa = str(typ_komorki).replace(' ', '_').replace('/', '_')
        print(f' -> {typ_komorki} ({adata_sub.n_obs} komórek)')
        policz_i_zapisz_statystyki(adata_sub, bezpieczna_nazwa)
