import sys
sys.stderr = open(snakemake.log[0], 'w')
sys.stdout = sys.stderr

import scanpy as sc

p = snakemake.params
adata = sc.read_h5ad(snakemake.input[0])
n_przed = adata.n_obs

adata.var['mt'] = adata.var_names.str.startswith('MT-')
adata.var['hb'] = adata.var_names.str.contains('^HB[AB]', regex=True)

sc.pp.calculate_qc_metrics(adata, qc_vars=['mt', 'hb'],
                           percent_top=None, inplace=True)

maska = ((adata.obs['n_genes_by_counts'] > p.min_genes) &
         (adata.obs['n_genes_by_counts'] < p.max_genes) &
         (adata.obs['pct_counts_mt']     < p.mt)        &
         (adata.obs['pct_counts_hb']     < p.hb))
adata = adata[maska, :].copy()

print(f'{snakemake.wildcards.sample}: przed QC {n_przed}, '
      f'po QC {adata.n_obs} komórek')

adata.write_h5ad(snakemake.output[0])
