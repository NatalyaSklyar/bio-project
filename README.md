# Индивидуальное задание: *Anopheles minimus*

## Краткое описание организма
*Anopheles minimus* - малярийный комар Юго-Восточной Азии, важный переносчик малярии в этом регионе.

- Вид: `Anopheles minimus`
- Сборка: `idAnoMini7.1`
- Assembly accession: `GCF_965234385.1`
- Длина генома: `240.2 Mb`
- Число scaffold: `323`
- Scaffold N50: `89.0 Mb`
- Contig N50: `1.19 Mb`
- Белок-кодирующих генов: `12 034`

## Входные данные
- Геном: `data/Anopheles minimus/GCF_965234385.1_idAnoMini7.1_genomic.fna`
- Аннотация: `data/Anopheles minimus/GCF_965234385.1_idAnoMini7.1_genomic.gff`
- Протеом: [GCF_965234385.1_idAnoMini7.1_protein.faa](data/Anopheles%20minimus/GCF_965234385.1_idAnoMini7.1_protein.faa)

Сводка по входным данным сохранена в [results/tables/input_summary.tsv](results/tables/input_summary.tsv).

Примечание: большие исходные файлы генома и аннотации сохранены локально, но не добавлены в GitHub-репозиторий из-за ограничения GitHub на размер файла.

## Файлы с результатами
- G4: [results/g4/g_quadruplexes.bed](results/g4/g_quadruplexes.bed)
- Z-DNA, ZHUNT: `results/zdna/zhunt_zdna.bed`
- Z-DNA, ZDNABERT: [results/zdna/zdnabert_zdna.bed](results/zdna/zdnabert_zdna.bed)
- Геномные регионы:
  - [genes.bed](results/regions/genes.bed)
  - [exons.bed](results/regions/exons.bed)
  - [introns.bed](results/regions/introns.bed)
  - [promoters_1000bp.bed](results/regions/promoters_1000bp.bed)
  - [downstream_200bp.bed](results/regions/downstream_200bp.bed)
  - [intergenic.bed](results/regions/intergenic.bed)

Примечание: файл `results/zdna/zhunt_zdna.bed` сохранён локально, но не добавлен в GitHub-репозиторий из-за ограничения GitHub на размер файла.

## Распределение структур по геному
Категории регионов считались отдельно, поэтому одна структура могла попасть сразу в несколько типов регионов.

| Region     |     G4 |   G4% |   ZHUNT | ZHUNT% | ZDNABERT | ZDNABERT% |
| ---------- | -----: | ----: | ------: | -----: | -------: | --------: |
| Exons      |  1 721 |  6.7% | 327 575 |  19.1% |   32 653 |     24.9% |
| Introns    | 12 731 | 49.4% | 871 407 |  50.8% |   62 570 |     47.6% |
| Promoters  |    792 |  3.1% | 102 414 |   6.0% |    8 605 |      6.6% |
| Downstream |    220 |  0.9% |  22 271 |   1.3% |    1 212 |      0.9% |
| Intergenic | 11 748 | 45.6% | 587 775 |  34.3% |   43 143 |     32.8% |

Таблицы:

- [g4_distribution_by_region.tsv](results/tables/g4_distribution_by_region.tsv)
- [zhunt_distribution_by_region.tsv](results/tables/zhunt_distribution_by_region.tsv)
- [zdnabert_distribution_by_region.tsv](results/tables/zdnabert_distribution_by_region.tsv)

## Гены, связанные с эпигенетикой
Поиск был выполнен по аннотациям белков и GFF как предварительный keyword-based поиск кандидатов.

| Family                       | Examples              | Координаты                                                         |
| ---------------------------- | --------------------- | ------------------------------------------------------------------ |
| DNMT-related                 | DMAP1                 | NC_139289.1:86233816-86235369(-)                                   |
| HDAC                         | HDAC1, HDAC3          | NC_139289.1:62844357-62846859(-); NC_139288.1:2469373-2472037(+)   |
| HAT                          | Tip60, Gcn5           | NC_139288.1:3659493-3661885(-); NC_139288.1:50693517-50697024(-)   |
| SET domain methyltransferase | G9a, E(z)             | NC_139288.1:21936535-21949140(-); NC_139289.1:51041369-51167252(-) |
| Polycomb                     | Su(z)12, Pc           | NC_139288.1:85371293-85377829(-); NC_139289.1:60094223-60100039(-) |
| Cohesin                      | vtd (RAD21), Nipped-B | NC_139288.1:52260187-52266806(+); NC_139289.1:2314102-2329397(+)   |
| SMC                          | SMC1, SMC3            | NC_139288.1:13243417-13252974(+); NC_139289.1:64687274-64691570(-) |

Число найденных кандидатов по семействам:

| Family                                     | Count |
| ------------------------------------------ | ----: |
| DNMT-related                               |     1 |
| HDAC                                       |    15 |
| HAT                                        |    32 |
| SET domain methyltransferase               |    23 |
| Polycomb                                   |     7 |
| Cohesin                                    |     4 |
| SMC                                        |    11 |
| HP1 / heterochromatin protein              |     1 |
| chromatin remodeler / SWI/SNF / ISWI / CHD |    13 |
| demethylase                                |    11 |

Файлы:

- [results/epigenetic_genes/epigenetic_gene_candidates.tsv](results/epigenetic_genes/epigenetic_gene_candidates.tsv)
- [results/epigenetic_genes/missing_families.tsv](results/epigenetic_genes/missing_families.tsv)

## Используемый код

Скрипты:

- [scripts/check_inputs.py](scripts/check_inputs.py) - проверка входных файлов и базовые статистики
- [scripts/make_regions.py](scripts/make_regions.py) - построение BED-регионов
- [scripts/find_g4.py](scripts/find_g4.py) - поиск G-квадруплексов
- [scripts/find_epigenetic_genes.py](scripts/find_epigenetic_genes.py) - поиск эпигенетических генов
- [scripts/intersect_g4_regions.py](scripts/intersect_g4_regions.py) - пересечение G4 с регионами
- [scripts/find_zdna_zhunt.py](scripts/find_zdna_zhunt.py) - поиск Z-DNA через ZHUNT
- [scripts/find_zdna_zdnabert.py](scripts/find_zdna_zdnabert.py) - поиск Z-DNA через ZDNABERT
- [scripts/intersect_zdna_regions.py](scripts/intersect_zdna_regions.py) - пересечение Z-DNA с регионами
- [scripts/make_report_tables.py](scripts/make_report_tables.py) - сборка итоговых таблиц
