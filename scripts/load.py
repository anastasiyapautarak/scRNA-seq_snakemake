'''
1 load_sample: wczytanie macierzy 10x jednej próbki i dopisanie metadanych
odczytanych z nazwy folderu (np. SC_040522_1G_stim -> dawca 040522, 1G, stim).
Kod z notebooka 1_data_and_filtration.ipynb (sekcja 2).
'''

import sys
sys.stderr = open(snakemake.log[0], 'w')
sys.stdout = sys.stderr

import os
import scanpy as sc

sample  = snakemake.wildcards.sample
katalog = os.path.dirname(snakemake.input.mtx)

adata = sc.read_10x_mtx(katalog, var_names='gene_symbols')

czesci = sample.split('_')
adata.obs['sample_id']   = sample
adata.obs['donor']       = czesci[1]
adata.obs['gravity']     = czesci[2]
adata.obs['stimulation'] = czesci[3]
adata.obs['sex']         = snakemake.params.sex[czesci[1]]

print(f'Wczytano {sample}: {adata.n_obs} komórek, {adata.n_vars} genów')

adata.write_h5ad(snakemake.output[0])
