# Wpływ symulowanej mikrograwitacji na transkryptom komórek odpornościowych człowieka: odtwarzalny potok scRNA-seq w Snakemake

**Autorzy:** Anastasiya Pautarak, Zofia Sikorska  
**Jednostka:** Wydział Biochemii, Biofizyki i Biotechnologii, Uniwersytet Jagielloński  
**Kurs:** Potoki obliczeniowe w bioinformatyce (WBT-BINF2-1.15), 2025/2026  
**Dane:** NCBI GEO, [GSE218936](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE218936)  
**Powiązana praca:** A. Pautarak, *Analiza komórek układu odpornościowego metodą sekwencjonowania RNA pojedynczych komórek w warunkach mikrograwitacji*, praca licencjacka, UJ 2026 (promotor: dr Adrian Kania). Analiza z pracy, w postaci notebooków Jupyter: [scRNA_microG_immunity](https://github.com/anastasiyapautarak/scRNA_microG_immunity)

---

## Streszczenie

Mikrograwitacja osłabia odpowiedź immunologiczną, ale nie wiadomo dokładnie, które typy komórek odpornościowych reagują najsilniej i jakie procesy się przy tym zmieniają. Analizujemy dane sekwencjonowania RNA pojedynczych komórek (scRNA-seq) komórek jednojądrzastych krwi obwodowej (PBMC) od dwóch dawców. Komórki hodowano w normalnej grawitacji (1G) i w symulowanej mikrograwitacji (µG), z pobudzeniem agonistą TLR7/8 (R848) lub bez niego. Potok przeprowadza kontrolę jakości, normalizację, automatyczną adnotację typów komórek (CellTypist), redukcję wymiarowości (PCA, UMAP) i klasteryzację (Leiden, Louvain). Następnie ocenia efekt partii, wskazuje geny najbardziej różniące µG od 1G w każdym typie komórek, sprawdza ich wzbogacenie w procesy Gene Ontology i mierzy zmianę puli aktywnych genów indeksem Jaccarda. Analiza, pierwotnie w trzech notebookach Jupyter uruchamianych ręcznie, została zapisana jako potok Snakemake. Cała analiza, od surowych macierzy zliczeń do raportu HTML, uruchamia się jednym poleceniem w przypiętym środowisku Conda.

## Pytania badawcze

1. Które populacje komórek odpornościowych występują w próbkach i czy ich skład zależy od warunku (1G vs µG, stim vs unstim)?
2. Czy próbki grupują się według warunku biologicznego, czy według dawcy (efekt partii)?
3. Które geny najbardziej różnią komórki w µG od komórek w 1G, globalnie i w każdym typie komórek?
4. W jakich procesach biologicznych (Gene Ontology) biorą udział te geny?
5. Które typy komórek najsilniej zmieniają pulę aktywnych genów w µG?

## Dane

Dane pochodzą z publicznej serii GEO GSE218936 (8 próbek, GSM6760291–GSM6760298). Są to przefiltrowane macierze zliczeń 10x Genomics (wynik Cell Ranger: `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`), po jednym folderze na próbkę.

| Próbka | Dawca | Płeć | Grawitacja | Stymulacja |
| --- | --- | --- | --- | --- |
| `SC_040522_1G_stim` | 040522 | K | 1G | R848 |
| `SC_040522_1G_unstim` | 040522 | K | 1G | brak |
| `SC_040522_uG_stim` | 040522 | K | µG | R848 |
| `SC_040522_uG_unstim` | 040522 | K | µG | brak |
| `SC_050322_1G_stim` | 050322 | M | 1G | R848 |
| `SC_050322_1G_unstim` | 050322 | M | 1G | brak |
| `SC_050322_uG_stim` | 050322 | M | µG | R848 |
| `SC_050322_uG_unstim` | 050322 | M | µG | brak |

PBMC od dwojga zdrowych dawców hodowano przez 16 h w normalnej grawitacji (1G) albo w symulowanej mikrograwitacji (µG; bioreaktor Rotating Wall Vessel, w którym ciągła rotacja hodowli uśrednia wektor grawitacji do zera). Następnie przez 9 h komórki stymulowano agonistą TLR7/8 (R848, naśladuje infekcję wirusową) albo pozostawiano bez stymulacji. Eksperyment i dane pochodzą z pracy Wu i wsp. (2024) [10].

Układ eksperymentu to 2 dawców × 2 warunki grawitacji × 2 warunki stymulacji, bez replikacji technicznych. Dawca, grawitacja i stymulacja są odczytywane z nazwy folderu próbki. Płeć dawcy jest przypisana w `config.yml`. Macierz zawiera 36 601 genów i 66 323 komórek przed kontrolą jakości.

## Metody

Wszystkie parametry są zapisane w `config.yml`. W nawiasach podano nazwę reguły w `Snakefile`.

### 1. Wczytanie danych (`load_sample`)

Macierz każdej próbki jest wczytywana funkcją `scanpy.read_10x_mtx` z symbolami genów jako nazwami zmiennych. Do każdej komórki dopisywane są metadane: `sample_id`, `donor`, `gravity`, `stimulation`, `sex`.

### 2. Kontrola jakości (`qc_filter`)

Dla każdej komórki liczone są: liczba wykrytych genów, odsetek odczytów z genów mitochondrialnych (`MT-`) i odsetek odczytów z genów hemoglobiny (`^HB[AB]`) (`scanpy.pp.calculate_qc_metrics`). Zostają komórki, które spełniają wszystkie warunki:

| Kryterium | Próg | Cel |
| --- | --- | --- |
| liczba genów | > 200 | usunięcie pustych kropli i szumu |
| liczba genów | < 4000 | usunięcie potencjalnych dubletów |
| odczyty mitochondrialne | < 10% | usunięcie komórek martwych i uszkodzonych |
| odczyty hemoglobiny | < 5% | usunięcie zanieczyszczenia erytrocytami |

Kryteria dotyczą pojedynczych komórek i są takie same dla wszystkich próbek, więc filtrowanie odbywa się osobno dla każdej próbki, równolegle.

### 3. Łączenie, normalizacja i PCA (`merge_normalize`)

Próbki są łączone w jeden obiekt AnnData (`anndata.concat`, `join="outer"`). Zliczenia w każdej komórce są normalizowane do sumy 10 000 i logarytmowane (`log1p`). Geny o wysokiej zmienności (HVG) są wybierane z progami: średnia 0,0125–3, znormalizowana dyspersja > 0,5. Analiza głównych składowych (PCA, 50 składowych, solver `arpack`) jest liczona na genach HVG. Wykres łokcia pokazuje wariancję wyjaśnianą przez kolejne składowe.

### 4. Adnotacja typów komórek (`annotate`)

Typy komórek są przypisywane automatycznie narzędziem CellTypist z modelem `Immune_All_Low`, wytrenowanym na komórkach układu odpornościowego z wielu tkanek. Model działa na danych znormalizowanych do 10 000 i zlogarytmowanych (krok 3).

### 5. Graf sąsiedztwa i UMAP (`embed`)

Graf k najbliższych sąsiadów (k = 15) jest budowany na 40 pierwszych składowych PCA. Na jego podstawie liczona jest projekcja UMAP. Dodawana jest kolumna `warunek` (np. `uG_stim`). UMAP jest rysowany w dwóch wersjach: bez legendy oraz z legendą pod wykresem (kolor → typ komórek i liczba komórek). Przy ponad 80 typach etykiety umieszczone bezpośrednio na wykresie nachodziłyby na siebie.

### 6a. Klasteryzacja (`cluster`)

Klasteryzacja grafowa algorytmami Leiden i Louvain z rozdzielczościami 0,3; 0,5; 0,8 i 1,0. Każda para (algorytm, rozdzielczość) to osobne zadanie, razem 8.

### 6b. Efekt partii (`batch_check`)

Ocena wizualna: UMAP osobno dla każdej próbki, z komórkami pozostałych próbek jako tłem. Ocena ilościowa: dla każdej próbki liczony jest średni profil w przestrzeni PCA (pseudobulk). Następnie liczona jest korelacja Pearsona między próbkami z hierarchicznym grupowaniem (clustermap), osobno dla próbek stymulowanych i niestymulowanych.

### 6c. Statystyki ekspresji (`expression_stats`)

Dla każdego genu liczona jest średnia i mediana ekspresji (dane po log1p) w każdym z czterech warunków. Obliczenia obejmują wszystkie komórki razem i każdy typ komórek liczący więcej niż 5 komórek. Geny są sortowane według bezwzględnej różnicy średnich 1G − µG, osobno dla komórek stim i unstim. 100 genów z największą różnicą tworzy listę dla danego typu komórek i stymulacji.

### 7. Wzbogacenie Gene Ontology (`go_enrichment`)

Każda lista 100 genów z kroku 6c jest analizowana w bazie `GO_Biological_Process_2023` przez serwer Enrichr (pakiet GSEApy, organizm: człowiek). Zapisywane są procesy z skorygowaną wartością p < 0,05 oraz wykres 10 najistotniejszych.

### 6d. Zmienność puli aktywnych genów (`jaccard`)

Gen uznaje się za aktywny w danej grupie komórek, gdy jego średnia ekspresja przekracza 0,05. Dla każdego typu komórek liczącego co najmniej 15 komórek porównywane są zbiory genów aktywnych w 1G (A) i w µG (B), osobno dla stim i unstim. Miarą jest indeks Jaccarda J = |A ∩ B| / |A ∪ B|. Zmienność to 1 − J: im wyższa, tym silniej mikrograwitacja zmienia pulę aktywnych genów.

### 8. Raport (`report`)

Wszystkie wykresy, najważniejsze tabele i wersje pakietów są zbierane w jednym samodzielnym pliku HTML (`output/report.html`).

## Implementacja

Potok jest zapisany w Snakemake. Każdy etap to reguła z określonym wejściem, wyjściem, plikiem log, środowiskiem Conda i skryptem Python (blok `script:`). Snakemake buduje z zależności między regułami skierowany graf acykliczny (DAG) i uruchamia niezależne zadania równolegle.

```text
1 load_sample ─► 2 qc_filter ─► 3 merge_normalize ─► 4 annotate ─► 5 embed
   (×8)            (×8)                                              │
        ┌──────────────────┬──────────────────┬──────────────────────┤
        ▼                  ▼                  ▼                      ▼
   6a cluster        6b batch_check   6c expression_stats       6d jaccard
   (×8: 2 alg.                          (checkpoint)
    × 4 rozdz.)                              ▼
        │                  │          7 go_enrichment
        │                  │          (× każda lista z 6c)
        └──────────────────┴──────────────────┴──────────────────────┘
                                     ▼
                                 8 report
```

Najważniejsze rozwiązania:

- **Znaki zastępcze.** Nazwy próbek są odczytywane z nazw folderów funkcją `glob_wildcards`. Reguły `load_sample` i `qc_filter` mają znak zastępczy `{sample}`, więc wykonują się 8 razy, równolegle.
- **Agregacja.** `merge_normalize` zbiera wyniki wszystkich próbek funkcją `expand`.
- **Reguła checkpoint.** Liczba typów komórek, a więc i list genów z kroku 6c, jest znana dopiero po adnotacji. Dlatego `expression_stats` to reguła `checkpoint`, której wynikiem jest katalog. Po jej wykonaniu funkcja `go_outputs` odczytuje powstałe listy, a Snakemake dopisuje do DAG po jednym zadaniu `go_enrichment` na listę.
- **Konfiguracja.** Wszystkie progi i parametry są w `config.yml`. Snakemake przelicza tylko reguły, na które wpłynęła zmiana, i wszystkie od nich zależne.
- **Środowisko.** Wersje pakietów są przypięte w `envs/scRNA.yml` (format `=X.Y.*`). Snakemake tworzy z niego środowisko automatycznie.
- **Pamięć.** Etapy, które nie potrzebują macierzy ekspresji (`cluster`, `batch_check`), wczytują dane w trybie `backed='r'`, więc macierz zostaje na dysku.

Schemat reguł można wygenerować poleceniem (wymaga programu `dot` z pakietu Graphviz):

```bash
snakemake --rulegraph | dot -Tsvg > rulegraph.svg
```

## Wyniki

### Najważniejsze wyniki (pełne dane, przebieg z 20.12.2026)

Wyniki są takie same jak w notebookach źródłowych: te same liczby komórek po QC, ten sam łokieć PCA, te same liczebności typów komórek i te same wartości indeksu Jaccarda.

**Kontrola jakości.** Z 66 323 komórek zostało 60 598 (91,4%).

| Próbka | Przed QC | Po QC |
| --- | ---: | ---: |
| SC_040522_1G_stim | 8 225 | 7 666 |
| SC_040522_1G_unstim | 6 986 | 6 508 |
| SC_040522_uG_stim | 11 285 | 10 530 |
| SC_040522_uG_unstim | 12 649 | 11 642 |
| SC_050322_1G_stim | 8 172 | 7 468 |
| SC_050322_1G_unstim | 6 318 | 5 445 |
| SC_050322_uG_stim | 3 628 | 3 382 |
| SC_050322_uG_unstim | 9 060 | 7 957 |

**PCA.** Łokieć wypada na PC7; składowe PC1–PC7 wyjaśniają 30,4% wariancji.

**Typy komórek.** CellTypist przypisał komórki do 83 typów. 58 z nich liczy więcej niż 5 komórek (próg kroku 6c; tę liczbę typów podaje praca licencjacka), a 26 co najmniej 100 komórek. Najliczniejsze to Tcm/Naive helper T cells (17 110), Tem/Temra cytotoxic T cells (7 372), CD16+ NK cells (4 314) i Tem/Trm cytotoxic T cells (4 142).

**Klasteryzacja.** Liczba klastrów rośnie z rozdzielczością: Leiden 17, 20, 25 i 30 klastrów, Louvain 16, 17, 21 i 23 klastry (rozdzielczości 0,3; 0,5; 0,8; 1,0).

**Efekt partii.** Wynik zależy od stymulacji:

- komórki stymulowane grupują się według grawitacji: r = 0,88 między próbkami 1G obu dawców i r = 0,78 między próbkami µG;
- komórki niestymulowane grupują się według dawcy: r = 0,95 (dawca 040522, 1G vs µG) i r = 0,90 (dawca 050322).

Bez pobudzenia różnice między dawcami są więc silniejsze niż efekt mikrograwitacji, a po pobudzeniu R848 efekt mikrograwitacji przeważa.

**Ekspresja i Gene Ontology.** Powstało 109 list genów (globalnie i dla typów komórek, osobno stim i unstim). Dla 104 z nich Enrichr znalazł istotne procesy GO (FDR < 0,05). W komórkach stymulowanych geny najbardziej różniące µG od 1G to m.in. FTL, CCL8, GBP5, CCL2, FTH1, GBP4 i GBP1. Najistotniejsze procesy dla wszystkich komórek razem:

| Lista | Proces GO | FDR |
| --- | --- | --- |
| stim | Response To Type II Interferon (GO:0034341) | 2,3 × 10⁻¹⁰ |
| stim | Cellular Response To Type II Interferon (GO:0071346) | 5,5 × 10⁻¹⁰ |
| stim | Defense Response To Symbiont (GO:0140546) | 2,9 × 10⁻⁹ |
| unstim | Response To Type II Interferon (GO:0034341) | 6,9 × 10⁻⁶ |
| unstim | Antigen Processing And Presentation Of Endogenous Peptide Antigen (GO:0002483) | 2,0 × 10⁻⁵ |

**Indeks Jaccarda.** Najsilniej pulę aktywnych genów w µG zmieniają nieliczne populacje: Megakaryocytes/platelets (stim, zmienność 0,74), Double-positive thymocytes (stim, 0,74), Myelocytes (unstim, 0,67) i Trm cytotoxic T cells (stim, 0,62). Są to małe populacje, więc te wartości wymagają ostrożnej interpretacji (patrz Ograniczenia).

### Pliki wynikowe

Wyniki zapisują się w katalogu `output/`:

| Krok | Plik | Zawartość |
| --- | --- | --- |
| 3 | `figures/elbow_plot_PCA.png` | wariancja wyjaśniana przez kolejne PC |
| 4 | `annotate/celltypist_labels.csv` | typ komórki przypisany każdej komórce |
| 5 | `figures/UMAP_z_labelami.png`, `figures/UMAP_bez_labeli.png` | UMAP z typami komórek |
| 6a | `cluster/{leiden,louvain}_{0.3,0.5,0.8,1.0}.csv/.png` | przypisanie do klastrów i UMAP |
| 6b | `batch_check/8_probek_UMAP.png` | UMAP osobno dla każdej próbki |
| 6b | `batch_check/korelacja_{stim,unstim}.png/.csv` | korelacja pseudobulk między próbkami |
| 6c | `expression_stats/<typ>_top100_{stim,unstim}.csv` | 100 genów najbardziej różniących µG i 1G |
| 6c | `expression_stats/<typ>_wszystkie_geny.csv` | średnia i mediana ekspresji wszystkich genów |
| 7 | `go_enrichment/GO_<typ>_{stim,unstim}.csv/.png` | istotne procesy GO i wykres |
| 6d | `jaccard/zmiennosc_komorek_jaccard.csv` | indeks Jaccarda i zmienność dla typów komórek |
| 8 | `report.html` | raport z wykresami, tabelami i wersjami pakietów (wykresy GO tylko dla wszystkich komórek razem) |

`<typ>` to nazwa typu komórek z CellTypist (spacje i `/` zamienione na `_`) albo `Globalne` dla wszystkich komórek razem.

## Odtwarzanie analizy

### Wymagania

- Conda (zalecana dystrybucja Miniforge) z ustawionym `channel_priority strict`:

  ```bash
  conda config --set channel_priority strict
  ```

- pełne dane (60 000 komórek × 36 601 genów) przeszły na komputerze z 16 GB RAM i 10 rdzeniami w ok. 8 minut (bez czasu tworzenia środowiska); najwięcej pamięci zużywa krok 6c
- dostęp do internetu przy pierwszym uruchomieniu (instalacja pakietów, pobranie modelu CellTypist) oraz w kroku 7 (serwer Enrichr)

### 1. Pobranie danych

```bash
mkdir -p input
wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218936/suppl/GSE218936_filtered_feature_bc_matrix.tar.gz
tar -xzf GSE218936_filtered_feature_bc_matrix.tar.gz -C input
```

Każda próbka ma osobny podkatalog, np. `input/SC_040522_1G_stim/`.

### 2. Środowisko Snakemake

```bash
conda env create -f envs/powb-snake.yml
conda activate powb-snake
```

### 3. Uruchomienie

```bash
# plan wykonania, bez uruchamiania zadań
snakemake --dryrun --quiet rules

# cały potok
snakemake --cores 9 --sdm conda
```

Przy pierwszym uruchomieniu Snakemake tworzy środowisko z `envs/scRNA.yml` w katalogu `.snakemake/conda`. Jeżeli potok zostanie przerwany, ponowne uruchomienie tego samego polecenia wykona tylko brakujące kroki.

Inny katalog z danymi można wskazać bez edycji plików:

```bash
snakemake --cores 9 --sdm conda --config datadir=sciezka/do/danych
```

### Wersje oprogramowania

Snakemake 9.27, Python 3.11, scanpy 1.11, anndata 0.12, CellTypist 1.7, GSEApy 1.3, leidenalg 0.10, louvain 0.8, umap-learn 0.5, pynndescent 0.5, numpy 2.4, scipy 1.16, pandas 2.3, matplotlib 3.11, seaborn 0.13. Dokładne wersje użyte w danym przebiegu są w tabeli na końcu raportu HTML.

## Struktura repozytorium

```text
.
├── Snakefile                # reguły i zależności potoku
├── LICENSE                  # GPL-3.0
├── config.yml               # parametry analizy
├── envs/
│   ├── powb-snake.yml       # środowisko do uruchamiania Snakemake'a
│   └── scRNA.yml            # środowisko reguł (scanpy, CellTypist, GSEApy, ...)
├── scripts/                 # skrypty Python, jeden na regułę
│   ├── load.py              # 1
│   ├── qc.py                # 2
│   ├── merge_normalize.py   # 3
│   ├── annotate.py          # 4
│   ├── embed.py             # 5
│   ├── cluster.py           # 6a
│   ├── batch_check.py       # 6b
│   ├── expression_stats.py  # 6c
│   ├── go_enrichment.py     # 7
│   ├── jaccard.py           # 6d
│   └── report.py            # 8
├── input/                   # dane z GEO (poza repozytorium)
├── output/                  # wyniki (poza repozytorium, z wyjątkiem report.html)
└── log/                     # logi zadań (poza repozytorium)
```

## Ograniczenia

- **Dwóch dawców.** Każdy warunek ma jedną próbkę na dawcę, więc nie da się oddzielić efektu warunku od zmienności między dawcami w testach statystycznych na poziomie próbek. Wyniki należy traktować jako eksploracyjne.
- **Ranking zamiast testu różnicowej ekspresji.** Listy genów w kroku 6c to ranking według różnicy średnich, bez wartości p. Nie są to geny istotnie różnicujące w sensie statystycznym.
- **Arbitralne progi.** Progi QC, próg ekspresji genu „aktywnego” (0,05) i liczba genów na liście (100) są ustalone z góry. Można je zmienić w `config.yml`.
- **Rzadkie typy komórek.** CellTypist przypisuje część komórek do typów rzadkich lub nietypowych dla PBMC (pojedyncze komórki). Kroki 6c i 6d pomijają typy z małą liczbą komórek, ale wyniki dla małych populacji są mniej wiarygodne.
- **Zależność od serwera Enrichr.** Krok 7 wymaga połączenia z zewnętrznym serwerem, a zawartość bazy GO może się zmieniać między wersjami.

## Różnice względem notebooków źródłowych

Potok odtwarza analizę z notebooków `1_data_and_filtration.ipynb`, `2_umap_analisys.ipynb` i `3_expression_analysis.ipynb` z następującymi zmianami:

- Kontrola jakości odbywa się osobno dla każdej próbki, przed połączeniem. Kryteria dotyczą pojedynczych komórek, więc wynik jest taki sam.
- Graf KNN jest liczony raz, na 40 składowych PCA. Notebooki liczyły go dwa razy: na 40 PC (punkt kontrolny używany w notebooku 3) i na 50 PC (wykresy w notebooku 2).
- CellTypist pobiera tylko model `Immune_All_Low`, a nie wszystkie dostępne modele.
- Gdy dla listy genów nie ma istotnych procesów GO, krok 7 zapisuje pustą tabelę i wykres z informacją, bo Snakemake wymaga plików wynikowych od każdego zadania.
- Na UMAP-ie w podziale na próbki (6b) każdy typ komórek ma ten sam kolor we wszystkich panelach. W notebooku kolory były przypisywane do kategorii obecnych w danej próbce, więc ten sam typ mógł mieć różne kolory w różnych panelach.
- Potok nie obejmuje oceny stresu komórkowego (`sc.tl.score_genes`, panel 9 markerów stresu) opisanej w rozdziale 4.6 pracy licencjackiej. Ta analiza jest dostępna tylko w notebookach.
- UMAP z typami komórek (krok 5) ma legendę pod wykresem zamiast etykiet na wykresie.
- Wersje pakietów są przypięte. scanpy 1.11 nie działa z umap-learn 0.6 i pynndescent 0.8, dlatego środowisko używa umap-learn 0.5 i pynndescent 0.5.

## Bibliografia

1. Mölder F., Jablonski K.P., Letcher B. i in. Sustainable data analysis with Snakemake. *F1000Research* 10:33 (2021).
2. Wolf F.A., Angerer P., Theis F.J. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology* 19:15 (2018).
3. Domínguez Conde C., Xu C., Jarvis L.B. i in. Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science* 376:eabl5197 (2022).
4. Traag V.A., Waltman L., van Eck N.J. From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports* 9:5233 (2019).
5. Blondel V.D., Guillaume J.-L., Lambiotte R., Lefebvre E. Fast unfolding of communities in large networks. *Journal of Statistical Mechanics* P10008 (2008).
6. McInnes L., Healy J., Melville J. UMAP: Uniform Manifold Approximation and Projection for dimension reduction. arXiv:1802.03426 (2018).
7. Fang Z., Liu X., Peltz G. GSEApy: a comprehensive package for performing gene set enrichment analysis in Python. *Bioinformatics* 39:btac757 (2023).
8. Kuleshov M.V., Jones M.R., Rouillard A.D. i in. Enrichr: a comprehensive gene set enrichment analysis web server 2016 update. *Nucleic Acids Research* 44:W90–W97 (2016).
9. Luecken M.D., Theis F.J. Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology* 15:e8746 (2019).
10. Wu F., Du H., Overbey E. i in. Single-cell analysis identifies conserved features of immune dysfunction in simulated microgravity and spaceflight. *Nature Communications* 15 (2024). doi:10.1038/s41467-023-42013-y.
11. Dane: NCBI Gene Expression Omnibus, seria GSE218936.

## Licencja

GPL-3.0 (wymóg kursu), pełna treść w pliku [`LICENSE`](LICENSE).
