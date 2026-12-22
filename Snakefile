configfile:
    'config.yml'

samples, = glob_wildcards(config['datadir'] + '/{sample}/matrix.mtx.gz')

rule all:
    input:
        'output/report.html'

#load_sample:
rule load_sample:
    conda:
        'envs/scRNA.yml'
    params:
        sex = config['sex']
    input:
        mtx = config['datadir'] + '/{sample}/matrix.mtx.gz'
    output:
        'output/raw/{sample}.h5ad'
    log:
        'log/load_sample/{sample}.log'
    script:
        'scripts/load.py'

#qc_filter:
rule qc_filter:
    conda:
        'envs/scRNA.yml'
    params:
        min_genes = config['min_genes'],
        max_genes = config['max_genes'],
        mt        = config['max_mt'],
        hb        = config['max_hb']
    input:
        rules.load_sample.output
    output:
        'output/qc/{sample}.h5ad'
    log:
        'log/qc_filter/{sample}.log'
    script:
        'scripts/qc.py'

#merge_normalize:
rule merge_normalize:
    conda:
        'envs/scRNA.yml'
    params:
        target_sum = config['target_sum'],
        min_mean   = config['hvg_min_mean'],
        max_mean   = config['hvg_max_mean'],
        min_disp   = config['hvg_min_disp']
    input:
        expand(rules.qc_filter.output, sample=samples)
    output:
        h5ad  = 'output/adata_pca.h5ad',
        elbow = 'output/figures/elbow_plot_PCA.png'
    log:
        'log/merge_normalize.log'
    script:
        'scripts/merge_normalize.py'

#annotate:
rule annotate:
    conda:
        'envs/scRNA.yml'
    params:
        model = config['celltypist_model']
    input:
        rules.merge_normalize.output.h5ad
    output:
        h5ad   = 'output/adata_annot.h5ad',
        labels = 'output/annotate/celltypist_labels.csv'
    log:
        'log/annotate.log'
    script:
        'scripts/annotate.py'

#embed:
rule embed:
    conda:
        'envs/scRNA.yml'
    params:
        n_neighbors = config['n_neighbors'],
        n_pcs       = config['n_pcs']
    input:
        rules.annotate.output.h5ad
    output:
        h5ad     = 'output/adata_umap.h5ad',
        umap     = 'output/figures/UMAP_bez_labeli.png',
        umap_lab = 'output/figures/UMAP_z_labelami.png'
    log:
        'log/embed.log'
    script:
        'scripts/embed.py'

#a_cluster:
rule cluster:
    conda:
        'envs/scRNA.yml'
    input:
        rules.embed.output.h5ad
    output:
        csv = 'output/cluster/{method}_{res}.csv',
        png = 'output/cluster/{method}_{res}.png'
    log:
        'log/cluster/{method}_{res}.log'
    script:
        'scripts/cluster.py'

#b_batch_check:
rule batch_check:
    conda:
        'envs/scRNA.yml'
    input:
        rules.embed.output.h5ad
    output:
        split       = 'output/batch_check/8_probek_UMAP.png',
        stim_png    = 'output/batch_check/korelacja_stim.png',
        unstim_png  = 'output/batch_check/korelacja_unstim.png',
        stim_csv    = 'output/batch_check/korelacja_stim.csv',
        unstim_csv  = 'output/batch_check/korelacja_unstim.csv'
    log:
        'log/batch_check.log'
    script:
        'scripts/batch_check.py'

#c_expression_stats:
checkpoint expression_stats:
    conda:
        'envs/scRNA.yml'
    params:
        top_n     = config['top_n'],
        min_cells = config['expr_min_cells']
    input:
        rules.embed.output.h5ad
    output:
        directory('output/expression_stats')
    log:
        'log/expression_stats.log'
    script:
        'scripts/expression_stats.py'

#go_enrichment:
rule go_enrichment:
    conda:
        'envs/scRNA.yml'
    params:
        gene_sets = config['go_gene_sets'],
        fdr       = config['go_fdr']
    input:
        'output/expression_stats/{name}_top' + str(config['top_n']) + '_{stim}.csv'
    output:
        csv = 'output/go_enrichment/GO_{name}_{stim}.csv',
        png = 'output/go_enrichment/GO_{name}_{stim}.png'
    log:
        'log/go_enrichment/{name}_{stim}.log'
    script:
        'scripts/go_enrichment.py'

#d_jaccard:
rule jaccard:
    conda:
        'envs/scRNA.yml'
    params:
        threshold = config['jaccard_threshold'],
        min_cells = config['jaccard_min_cells']
    input:
        rules.embed.output.h5ad
    output:
        'output/jaccard/zmiennosc_komorek_jaccard.csv'
    log:
        'log/jaccard.log'
    script:
        'scripts/jaccard.py'

def go_outputs(wildcards):
    katalog = checkpoints.expression_stats.get(**wildcards).output[0]
    names, stims = glob_wildcards(
        katalog + '/{name}_top' + str(config['top_n']) + '_{stim}.csv')
    return expand(rules.go_enrichment.output.csv, zip, name=names, stim=stims) \
         + expand(rules.go_enrichment.output.png, zip, name=names, stim=stims)

rule report:
    conda:
        'envs/scRNA.yml'
    params:
        top_n = config['top_n']
    input:
        labels   = rules.annotate.output.labels,
        elbow    = rules.merge_normalize.output.elbow,
        umap     = rules.embed.output.umap,
        umap_lab = rules.embed.output.umap_lab,
        cluster  = expand(rules.cluster.output.png,
                          method=config['cluster_methods'],
                          res=config['resolutions']),
        batch    = rules.batch_check.output,
        expr     = rules.expression_stats.output,
        go       = go_outputs,
        jaccard  = rules.jaccard.output
    output:
        'output/report.html'
    log:
        'log/report.log'
    script:
        'scripts/report.py'
