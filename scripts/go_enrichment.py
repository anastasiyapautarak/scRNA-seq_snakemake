import sys
sys.stderr = open(snakemake.log[0], 'w')
sys.stdout = sys.stderr

import time
import pandas as pd
import gseapy as gp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p     = snakemake.params
out   = snakemake.output
nazwa = f'{snakemake.wildcards.name}_{snakemake.wildcards.stim}'

geny = pd.read_csv(snakemake.input[0], index_col=0).index.tolist()


def pusty_wynik(komunikat):
    '''Zapisuje pustą tabelę i wykres z komunikatem.'''
    print(komunikat)
    pd.DataFrame(columns=['Term', 'Adjusted P-value', 'Genes']).to_csv(
        out.csv, index=False)
    fig, ax = plt.subplots(figsize=(8, 2))
    ax.text(0.5, 0.5, f'Gene Ontology: {nazwa}\n{komunikat}',
            ha='center', va='center')
    ax.axis('off')
    fig.savefig(out.png, dpi=100, bbox_inches='tight')
    plt.close(fig)


if len(geny) < 5:
    pusty_wynik('Za mało genów na liście (< 5)')
    sys.exit(0)
for proba in range(1, 6):
    try:
        enr = gp.enrichr(gene_list=geny, gene_sets=[p.gene_sets],
                         organism='human', outdir=None, cutoff=p.fdr)
        break
    except Exception as e:
        print(f'Próba {proba}: błąd połączenia z Enrichr: {e}')
        if proba == 5:
            raise
        time.sleep(30 * proba)

wyniki_istotne = enr.results[enr.results['Adjusted P-value'] < p.fdr]

if wyniki_istotne.empty:
    pusty_wynik(f'Brak istotnych szlaków (FDR < {p.fdr})')
else:
    wyniki_istotne.to_csv(out.csv, index=False)
    ax = gp.barplot(enr.results, column='Adjusted P-value',
                    title=f'Gene Ontology: {nazwa}', top_term=10,
                    cutoff=p.fdr, figsize=(8, 6),
                    color='darkblue', edgecolor='black')
    ax.figure.savefig(out.png, dpi=150, bbox_inches='tight')
    plt.close('all')
    print(f'{nazwa}: {len(wyniki_istotne)} istotnych szlaków')
