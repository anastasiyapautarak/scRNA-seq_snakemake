
import sys
sys.stderr = open(snakemake.log[0], 'w')
sys.stdout = sys.stderr

import scanpy as sc
import celltypist
from celltypist import models

adata = sc.read_h5ad(snakemake.input[0])

# Pobranie tylko potrzebnego modelu (jeśli nie ma go jeszcze na dysku)
models.download_models(force_update=False, model=snakemake.params.model)
model = models.Model.load(model=snakemake.params.model)

predictions = celltypist.annotate(adata, model=model)
adata.obs['cell_type'] = predictions.predicted_labels['predicted_labels']

if 'conf_score' in predictions.predicted_labels.columns:
    adata.obs['cell_type_conf'] = predictions.predicted_labels['conf_score']

if 'majority_voting' in predictions.predicted_labels.columns:
    adata.obs['cell_type_majority'] = \
        predictions.predicted_labels['majority_voting']

print('Liczba komórek w typach:')
print(adata.obs['cell_type'].value_counts().to_string())

adata.obs[['sample_id', 'cell_type']].to_csv(snakemake.output.labels)
adata.write_h5ad(snakemake.output.h5ad)
