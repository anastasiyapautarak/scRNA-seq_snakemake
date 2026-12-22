import sys
sys.stderr = open(snakemake.log[0], 'w')
sys.stdout = sys.stderr

import os
import base64
import platform
import datetime
from importlib.metadata import version
import pandas as pd

inp   = snakemake.input
top_n = snakemake.params.top_n


def img(sciezka, szer='100%'):
    '''Znacznik <img> z obrazem PNG osadzonym w HTML.'''
    with open(sciezka, 'rb') as f:
        dane = base64.b64encode(f.read()).decode()
    return f'<img src="data:image/png;base64,{dane}" style="max-width:{szer}">'


def tabela(df, **kwargs):
    return df.to_html(classes='tab', border=0, **kwargs)


html = []

etykiety = pd.read_csv(inp.labels, index_col=0)
na_probke = etykiety['sample_id'].value_counts().sort_index() \
                    .rename('Liczba komórek').to_frame()
na_typ = etykiety['cell_type'].value_counts() \
                 .rename('Liczba komórek').to_frame()

html.append('<h2>1–2. Wczytanie i kontrola jakości</h2>')
html.append(f'<p>Po kontroli jakości zostało <b>{len(etykiety)}</b> komórek '
            f'z <b>{len(na_probke)}</b> próbek.</p>')
html.append(tabela(na_probke))

html.append('<h2>3. Normalizacja i PCA</h2>')
html.append(img(inp.elbow, '800px'))

html.append('<h2>4. Adnotacja typów komórek (CellTypist)</h2>')
html.append(f'<p>Rozpoznano <b>{len(na_typ)}</b> typów komórek.</p>')
html.append(tabela(na_typ))

html.append('<h2>5. KNN i UMAP</h2>')
html.append(img(inp.umap_lab))
html.append(img(inp.umap, '700px'))

html.append('<h2>6a. Klasteryzacja (Leiden, Louvain)</h2>')
html.append('<div class="siatka">')
for png in inp.cluster:
    html.append(img(png))
html.append('</div>')

html.append('<h2>6b. Efekt partii</h2>')
batch = [f for f in inp.batch if f.endswith('.png')]
html.append(img([f for f in batch if '8_probek' in f][0]))
html.append('<div class="siatka2">')
for png in [f for f in batch if 'korelacja' in f]:
    html.append(img(png))
html.append('</div>')

html.append(f'<h2>6c. Ekspresja: top {top_n} genów 1G vs uG</h2>')
for status in ['stim', 'unstim']:
    plik = os.path.join(inp.expr[0], f'Globalne_top{top_n}_{status}.csv')
    if os.path.exists(plik):
        df = pd.read_csv(plik, index_col=0).head(20)
        kol = [c for c in df.columns
               if c.startswith('srednia_') or c.startswith('roznica_')]
        html.append(f'<h3>Wszystkie komórki, {status} (20 pierwszych genów)</h3>')
        html.append(tabela(df[kol].round(3)))

html.append('<h2>7. Gene Ontology (Enrichr)</h2>')
go_csv = sorted(f for f in inp.go if f.endswith('.csv'))
go_png = sorted(f for f in inp.go if f.endswith('.png'))
podsum = []
for plik in go_csv:
    lista = os.path.basename(plik)[3:-4] 
    df = pd.read_csv(plik)
    podsum.append({'Lista genów': lista,
                   'Istotne szlaki': len(df),
                   'Najistotniejszy szlak': df['Term'].iloc[0] if len(df) else '',
                   'FDR': df['Adjusted P-value'].iloc[0] if len(df) else None})
podsum = pd.DataFrame(podsum)
html.append(f'<p>Przeanalizowano <b>{len(podsum)}</b> list genów.</p>')
html.append(tabela(podsum, index=False))
html.append('<h3>Wszystkie komórki (stim i unstim)</h3><div class="siatka2">')
for png in [f for f in go_png if os.path.basename(f).startswith('GO_Globalne_')]:
    html.append(img(png))
html.append('</div>')
html.append('<p>Wykresy GO dla poszczególnych typów komórek są w katalogu '
            '<code>output/go_enrichment/</code>.</p>')

html.append('<h2>6d. Indeks Jaccarda: aktywne geny uG vs 1G</h2>')
jac = pd.read_csv(inp.jaccard[0])
html.append(tabela(jac.round(3), index=False))


pakiety = ['scanpy', 'anndata', 'numpy', 'scipy', 'pandas', 'matplotlib',
           'seaborn', 'igraph', 'leidenalg', 'louvain', 'umap-learn',
           'pynndescent', 'celltypist', 'gseapy']
wersje = pd.DataFrame({'Pakiet': ['python'] + pakiety,
                       'Wersja': [platform.python_version()]
                                 + [version(p) for p in pakiety]})
html.append('<h2>Wersje pakietów</h2>')
html.append(tabela(wersje, index=False))

styl = '''
body { font-family: sans-serif; max-width: 1200px; margin: 2em auto;
       padding: 0 1em; color: #222; line-height: 1.5; }
h1 { border-bottom: 2px solid #222; }
h2 { margin-top: 2em; border-bottom: 1px solid #ccc; }
img { display: block; margin: 1em 0; height: auto; }
.siatka  { display: grid; grid-template-columns: repeat(4, 1fr); gap: 8px; }
.siatka2 { display: grid; grid-template-columns: repeat(2, 1fr); gap: 8px; }
.tab { border-collapse: collapse; font-size: 0.9em; margin: 1em 0; }
.tab th, .tab td { padding: 3px 10px; border-bottom: 1px solid #ddd;
                   text-align: left; }
summary { cursor: pointer; font-weight: bold; }
'''

teraz = datetime.datetime.now().strftime('%Y-%m-%d %H:%M')
strona = f'''<!doctype html>
<html lang="pl"><head><meta charset="utf-8">
<title>Raport: scRNA-seq PBMC w mikrograwitacji</title>
<style>{styl}</style></head><body>
<h1>Raport: scRNA-seq PBMC w mikrograwitacji (GSE218936)</h1>
<p>Wygenerowano: {teraz}</p>
{''.join(html)}
</body></html>'''

with open(snakemake.output[0], 'w') as f:
    f.write(strona)
print(f'Zapisano raport: {snakemake.output[0]}')
