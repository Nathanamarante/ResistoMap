# ResistoMap

**A BLASTn screen for antimicrobial resistance genes in 716 public *Salmonella enterica* genome assemblies from Brazil.**

![Python](https://img.shields.io/badge/Python-3.13-3776AB?logo=python&logoColor=white)
![Jupyter](https://img.shields.io/badge/Jupyter-Google%20Colab-F37626?logo=jupyter&logoColor=white)
![BLAST+](https://img.shields.io/badge/BLAST%2B-2.12.0-005571)
![Status](https://img.shields.io/badge/status-discontinued%2C%20rewrite%20planned-lightgrey)

🇧🇷 [Leia em português](README.pt.md)

> **Read this first.** This project is **discontinued** and this repository will not be updated. It is the
> **coursework version**, kept public as a record of where the work started. The analysis will be rewritten
> from scratch in [ResistoMapBr](https://github.com/Nathanamarante/ResistoMapBr); as of December 2026 that
> rewrite has not started.
>
> **How this page is organised.** [Method](#method-as-implemented) and
> [Results](#results-as-the-notebook-reports-them) describe only what `ResistoMap.ipynb` does and what its
> saved outputs show. Several of those results are wrong. That was found afterwards, in a review made in
> December 2026, which is **not part of the notebook** and has its own section:
> [Known issues](#known-issues-review-after-the-course).
>
> **Tools.** The only sequence-search tool this project runs is NCBI BLAST+ (`makeblastdb` and `blastn`).
> No dedicated resistance-gene caller was used: not AMRFinderPlus, not ResFinder, not RGI.

---

## Contents

- [What this project does](#what-this-project-does)
- [What is in this repository](#what-is-in-this-repository)
- [Data](#data)
- [Method, as implemented](#method-as-implemented)
- [Results, as the notebook reports them](#results-as-the-notebook-reports-them)
- [Known issues (review after the course)](#known-issues-review-after-the-course)
- [Reproducing it](#reproducing-it)
- [What the rewrite will change](#what-the-rewrite-will-change)
- [Course, authorship and credits](#course-authorship-and-credits)
- [References](#references)
- [Licence and data terms](#licence-and-data-terms)

---

## What this project does

Antimicrobial resistance (AMR) is routinely tracked through genome surveillance: public databases hold large
numbers of assembled bacterial genomes with their metadata, and the resistance genes they carry can be read
from the sequence. *Salmonella enterica* is one of the leading causes of foodborne disease worldwide. When the
data for this project were retrieved, NCBI Pathogen Detection listed 4,783 *S. enterica* isolates from Brazil.

The project asks a narrow question of that public data:

> Among assembled *S. enterica* genomes deposited from Brazil, which resistance determinants are present, how
> often, and do isolates from different sources carry different numbers of them?

Everything is in one Jupyter notebook written for Google Colab. It reads genome assemblies and reference
tables that had been downloaded by hand to Google Drive, and then:

1. computes assembly metrics from each FASTA file and applies inclusion and quality criteria;
2. standardises the taxon name and the isolation source;
3. screens every genome with a local BLASTn search, using 75 CARD reference sequences as queries;
4. builds a genome × reference-sequence presence/absence matrix;
5. runs descriptive statistics, a Kruskal–Wallis comparison between isolation sources, a Jaccard
   co-occurrence analysis, a multidrug-resistance classification, a PCA and a set of plots.

It was written as the final project of a graduate course and is kept at that scope. It is **not** a validated
AMR genotyping method. Dedicated tools exist for that
([AMRFinderPlus](https://github.com/ncbi/amr), [ResFinder](https://cge.food.dtu.dk/services/ResFinder/),
[RGI](https://github.com/arpcard/rgi)); none of them was used here.

The first README of this repository announced two things that were never implemented: detection with
AMRFinderPlus as the main method, and a comparison between *S. enterica* and *S. bongori*. The notebook
contains neither.

---

## What is in this repository

```
ResistoMap/
├── ResistoMap.ipynb                  # the whole project: 84 cells (33 code), Portuguese, written for Colab
├── README.md / README.pt.md          # this file
├── audit/
│   ├── check_readme_numbers.py       # review script, written after the course (standard library only)
│   └── output.txt                    # what that script prints
└── Data/ResistoMap/
    ├── CARD Dataset (Referência)/    # leftovers of a first approach; read only by disabled cells
    │   ├── [ARO_*]-*.fasta                   # 8 single-gene CARD downloads (6 ARO accessions)
    │   └── Metadados CARD final/
    │       └── metadados_card_final.csv      # 13 rows, 7 ARO accessions
    └── NCBI Salmonella Enterica/data_arquivos/
        ├── GCA_*_genomic.fna                 # 389 assemblies: 362 of the 716 in the cohort, 27 QC rejects
        ├── data_summary.tsv                  # NCBI Datasets summary table, 4,561 assemblies (never read)
        ├── 2_inclusão_exclusão/              # the 716 genomes that passed the criteria, with metadata
        ├── 3_padronizacao/                   # same table after taxon-name standardisation
        ├── 5_remoção_duplicatas/             # same table after source standardisation and duplicate check
        ├── 6_genes_resistencia/              # the 8,557 BLASTn rows that passed the filters
        ├── 8_analises_estatisticas/          # Jaccard co-occurrence matrix (33 × 33)
        ├── 9_analises_avancadas/             # first MDR table (the one reporting 0% MDR)
        └── 10_visualizacao_resultados/       # 4 of the 6 figures the notebook saves
```

**Written by the notebook to Google Drive and never committed:** the assembly metrics of all 774 files
(`métricas_fundamentais.csv`), the source standardisation table, the 75-sequence BLAST query set
(`card_salmonella_genes.fasta`), the presence/absence matrix, the prevalence tables by sequence and by drug
class, the second MDR table (`classificacao_mdr_corrigida.csv`), the PCA coordinates, and two figures (the
heatmap by source and the co-occurrence network).

**Read by the notebook and not in the repository:** the isolate export (`NCBI dataset isolates.csv`), CARD's
`nucleotide_fasta_protein_homolog_model.fasta`, the two tables derived from CARD by a cell that is now
disabled (`referencia_card_salmonella.csv`, `referencia_card_completa.csv`), and 354 of the 716 cohort
assemblies. See [Reproducing it](#reproducing-it).

---

## Data

| Source | What was taken | What the notebook does with it |
|---|---|---|
| [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/) | isolate browser export: 4,783 records, *S. enterica*, Brazil, 17 columns | joined to the assemblies by accession. The code uses six columns: `Assembly`, `#Organism group`, `Location`, `Create date`, `Isolation source`, `BioSample`. The other eleven, among them `Serovar`, `Computed types` and `AMR genotypes`, are carried into the output tables and never read |
| [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/) | 774 genome assemblies (FASTA), downloaded by hand | assembly metrics, and the sequence each BLAST search is run against. The notebook has no download step and no accession list: it processes whatever FASTA files are in the folder |
| [CARD](https://card.mcmaster.ca/) | `nucleotide_fasta_protein_homolog_model.fasta` and `aro_index.tsv` | 75 sequences used as BLAST queries, and the drug class of each |

The data were retrieved in early November 2026: the assembly table ends at submissions of 2026-11-06 and the
CARD downloads carry the same date. The export date and the CARD version are not recorded anywhere.

The export column `AMR genotypes` holds the resistance genotype that NCBI publishes for each isolate. The
notebook's own method notes mention that the NCBI data come "with AMR genes already annotated in many cases",
but no cell uses that column. It is used only in the review described under
[Known issues](#known-issues-review-after-the-course).

---

## Method, as implemented

```
 isolate export (4,783 records)      774 assembly FASTA files         CARD protein homolog model
 six of its 17 columns are used      (already on Drive)               nucleotide FASTA
              │                              │                                 │
              │                 metrics computed from each FASTA      keep the records whose ARO accession
              │                 (contigs, length, N50, GC, Ns)        is in the "Salmonella" reference table
              │                              │                                 │
              └────── join on accession ─────┤                         75 query sequences
                                             ▼                                 │
                      inclusion and quality criteria: 716 genomes              │
                                             │                                 │
                      taxon and isolation-source standardisation               │
                                             │                                 │
                                             ▼                                 ▼
                    per genome: makeblastdb, then blastn with default options (75 queries vs genome)
                    keep rows with identity ≥ 95% and alignment length / query length ≥ 90%
                                             │
                                       8,557 rows kept
                                             ▼
                    presence/absence matrix: 716 genomes × 43 reference sequences
                                             │
      ┌──────────────┬────────────────┬──────┴─────────┬──────────────┬─────────────────┐
  prevalence    Kruskal–Wallis    Jaccard          MDR, three      PCA, two       plots by state
  per sequence  by source         co-occurrence    or more classes components     and by year
```

**Cohort.** For each of the 774 FASTA files the notebook computes the number of contigs, total length,
largest contig, N50, GC content and number of `N` bases, and joins the result to the isolate export on the
accession parsed from the file name. All 774 match. Mandatory criteria: `#Organism group` contains
*Salmonella enterica*; `Location` contains *Brazil*; total length between 3.5 and 6.0 Mb; at least one contig.
One assembly is kept per BioSample (highest N50, then fewest contigs). Quality criteria: N50 ≥ 50 kb; fewer
than 500 contigs; fewer than 1,000 `N`.

774 files → 774 pass the mandatory criteria → 774 after the per-BioSample step → **716** pass the quality
criteria. A missing isolation source is filled with `Desconhecido` rather than excluded. `Year` is the first
four characters of `Create date`.

**Standardisation.** The taxon name goes through a five-entry table (every record already reads *Salmonella
enterica*, so nothing changes). The isolation source is mapped by exact match through a 24-entry lookup table
onto six named categories, five of which occur in this cohort; anything not in the table becomes
`Outros/Desconhecido`. A second duplicate check follows and removes nothing.

**Query set.** A reference table built from CARD's `aro_index.tsv` flags a record as *Salmonella* when the
source organism in CARD's FASTA header, or the ARO name, contains the word. The BLAST cell then keeps the
sequences of the protein homolog model FASTA whose description contains one of those ARO accessions: 75
sequences. Only the protein homolog model is used, so resistance by point mutation is outside the search.

**Screening.** For each genome the notebook builds a nucleotide BLAST database from the assembly
(`makeblastdb`) and searches the 75 sequences against it (`blastn`, no options other than the output
format). The thresholds are applied afterwards in pandas: a row is kept when identity is at least 95% and
alignment length divided by query length is at least 90%. Every row that passes is kept; there is no best-hit
selection. A reference sequence with at least one kept row in a genome is recorded as present in that genome.

**Analyses.** Prevalence per reference sequence and per CARD drug class; Kruskal–Wallis test on the number of
sequences per genome across the standardised sources (groups with more than five genomes); Jaccard similarity
between the 33 sequences present in at least 1% of genomes, with a clustered heatmap and a network of pairs at
Jaccard ≥ 0.2; a multidrug-resistance (MDR) flag for genomes with three or more drug classes, computed twice;
PCA of the standardised binary matrix; a heatmap of prevalence by source; mean count per state and per year;
a Ward dendrogram of 100 randomly sampled genomes.

---

## Results, as the notebook reports them

Everything in this section is the notebook's saved output, reported as printed. The next section explains
which of these numbers do not mean what they appear to mean.

| | |
|---|---|
| Genomes screened | 716 |
| BLASTn rows passing the filters (the notebook calls them "resistance genes identified") | 8,557 |
| Reference sequences with at least one passing row ("distinct genes") | 43 of 75 |
| Reference sequences per genome | mean 10.08, median 9, range 4–24 |
| Kruskal–Wallis across the six sources | H = 115.93, p = 2.28 × 10⁻²³ |
| MDR, first classification | 0.00% |
| MDR, second ("corrected") classification | 100.00% |
| PCA | PC1 24.73%, PC2 16.20% of the variance |

**Most prevalent reference sequences** (the notebook prints the top 15): `AAC(6')-Iaa`, `AAC(6')-Iy` and
`sdiA` 100%; `MdtK` 99.2%; `mdsA` and `golS` 93.9%; `mdsB` and `mdsC` 93.6%; `FosA7` 32.0%; `CMY-23` 26.1%;
`aadA21`, `aadA22`, `aadA23` and `aadA24` 12.7% each; `TEM-103` 9.9%.

![Top 20 most prevalent reference sequences](Data/ResistoMap/NCBI%20Salmonella%20Enterica/data_arquivos/10_visualizacao_resultados/prevalencia_barras_genes.png)

**Sequences per genome by standardised isolation source:**

| Source category | Genomes | Mean | Median |
|---|---|---|---|
| Alimento (Carne/Processados): meat and processed products | 55 | 12.35 | 10 |
| Alimento (Geral): food, general | 15 | 10.40 | 10 |
| Ambiental (Água): water | 60 | 8.22 | 8 |
| Animal (Avícola): poultry | 41 | 10.15 | 8 |
| Clínico (Humano/Animal): clinical | 112 | 8.08 | 8 |
| Outros/Desconhecido: other or unknown | 433 | 10.55 | 10 |

**What the notebook concludes** (its closing text cells): that 0% of the isolates are multidrug-resistant;
that several `blaTEM` variants were found (`TEM-1`, `TEM-103`, `TEM-135`) and that their clustering in the
co-occurrence network suggests clonal spread of specific plasmids; that Goiás had the highest mean number of
genes per genome, followed by Minas Gerais; that `golS`, `sdiA` and the `mdsABC` system are intrinsic
determinants conserved in the chromosome; and that gene presence is not phenotypic resistance. The first three
do not hold (issues 7, 2 and 10 below).

Four of the six figures the notebook saves are committed: the top-20 bar chart above, the dendrogram, the mean
count per state and the mean count per year. Seven more plots exist only as outputs embedded in the notebook.

---

## Known issues (review after the course)

**Nothing in this section is in the notebook.** It is a review of the notebook's code and of the committed
tables, made in December 2026, after the course had ended. Every count is recomputed by
[`audit/check_readme_numbers.py`](audit/check_readme_numbers.py), which needs only the Python standard
library; its output is saved in [`audit/output.txt`](audit/output.txt). Statements that depend on something
the repository does not contain are marked as such.

In short:

- Three quarters of what the notebook counts as resistance genes are chromosomal genes that nearly every
  *S. enterica* carries.
- The 43 "distinct genes" are 19 distinct detection patterns: alleles of one gene are counted separately.
- Set against the resistance genotypes NCBI publishes for the same assemblies, the screen detects about one
  third of the acquired resistance genes, and most of the allele names it reports are not the allele present.
- Both MDR figures, the state ranking and the year trend are artefacts of the code or of the metadata.

### A. Visible in the notebook's own code and tables

**1. Chromosomal genes are counted as resistance.** Eight of the 43 reference sequences are chromosomal genes
of *S. enterica*: `AAC(6')-Iaa` and `AAC(6')-Iy` (one chromosomal acetyltransferase gene matched under two
names; it is normally silent, [Magnet *et al.*, 1999](https://doi.org/10.1128/jb.181.21.6650-6655.1999)),
`mdsA`, `mdsB`, `mdsC` and their regulator `golS` (an efflux system), `MdtK` (a transporter) and `sdiA` (a
regulator). They are found in 93.6% to 100% of the cohort and supply **7.7 of the mean 10.1 sequences per
genome (77%)**. They are the first eight bars of the figure above. The 44 genomes without the `mds`/`golS`
block are all serovar Typhi or Paratyphi A. The notebook's discussion does call these genes intrinsic, but its
counts, the group comparison, the PCA and the MDR classification all include them. With the eight set aside,
**336 of the 716 genomes have no hit at all**.

**2. Alleles of one gene are counted as separate genes.** The BLAST cell keeps every reference sequence that
passes the thresholds, so a genome with one `blaTEM` gene is scored as carrying nine. Nine `TEM` references
match exactly the same 71 genomes; four `aadA` references the same 91; four `CTX-M` references the same 31;
three `MCR-1` references the same 10; five more `CTX-M` references the same 2. Overall the 43 sequences form
**19** distinct detection patterns. In the figure these are the bars of identical height. The notebook reads
the tight cluster of `TEM` variants in its co-occurrence network as a sign of clonal plasmid spread; the
cluster is this artefact.

**3. The 8,557 are alignment rows, not genes.** They correspond to 7,216 distinct genome × reference pairs;
the rest are additional rows for a pair already counted. The "coverage" value is alignment length over query
length, which is why 116 rows exceed 100%. The table keeps neither the contig nor the coordinates of a hit,
so hits cannot be located or told apart.

### B. Set against the genotypes NCBI publishes (not part of the notebook)

The isolate export has a column, `AMR genotypes`, that no cell of the notebook reads. It holds the resistance
genotype NCBI Pathogen Detection publishes for each assembly, which NCBI computes with its own tool,
AMRFinderPlus ([NCBI pathogen FTP, ReadMe](https://ftp.ncbi.nlm.nih.gov/pathogen/ReadMe.txt)).
**AMRFinderPlus was not run in this project**; the column simply came with the download. It is filled for 675
of the 716 genomes and is used here, after the fact, as an outside reference. It is a second computational
prediction, not a ground truth.

**4. Most allele names are not the allele present.** What NCBI reports for the genomes behind each BLAST
label:

| BLAST label in the notebook's tables | Genomes | NCBI's call for the same genomes |
|---|---|---|
| `CMY-23` | 187 | `blaCMY-2` in all 187 |
| `QnrB5` | 52 | `qnrB19` in all 52 |
| `CTX-M-4`, `-5`, `-6`, `-7` | 31 | `blaCTX-M-2` in all 31 |
| `CTX-M-83`, `-84`, `-85`, `-86`, `-90` | 2 | `blaCTX-M-65` in both |
| `MCR-1.6`, `-1.19`, `-1.23` | 10 | `mcr-1.1` in all 10 |
| `aadA21`, `-22`, `-23`, `-24` | 91 | `aadA1` in 87, `aadA22` in the other 4 |
| `AAC(6')-Ib11`, `AAC(6')-Ib-cr8` | 7 | `aac(6')-Ib` or `aac(6')-Ib'`, not the `-cr` variant |
| nine `TEM` labels | 71 | `blaTEM-1` in 66, `blaTEM-135` in 3: the right name is one of the nine |
| `Sent_cmlA` | 8 | `cmlA1` in 7, `cmlA4` in 1 |
| `FosA7`, `dfrA8`, `dfrA25`, `MCR-9.1` | 229, 12, 3, 1 | the same gene (`fosA7` sub-variants in 9 of the 229) |

The gene families are right. The allele names of the `CMY`, `CTX-M`, `QnrB`, `MCR-1` and `aadA` groups are
not, and they are the names in every table and figure. The project's own table already hints at it: none of
those labels has a perfect match in any genome (`CMY-23` is at 99.91% identity in all 187), while `dfrA8`,
`dfrA25` and `MCR-9.1` match at 100%.

**5. About two thirds of the acquired resistance genes are not detected.** Counting one determinant per gene
group per genome, with the chromosomal block and point mutations left out and any allele accepted as a match
(any `aadA` for any `aadA`), NCBI reports 2,062 acquired determinants in the 675 genomes. The BLAST screen has
a hit for **705 of them (34%)**. It reports nothing that NCBI does not.

- The figure barely moves with the counting rule: 34.8% if only NCBI entries tagged `COMPLETE` are counted,
  33.8% if `sul1`/`sul2`/`sul3`, `mcr-1`/`mcr-9` and `fosA3`/`fosA7` are kept apart.
- It leans on one gene. 229 of the 705 are `fosA7`, which was first described as a chromosomal gene of serovar
  Heidelberg ([Rehman *et al.*, 2017](https://doi.org/10.1128/AAC.00410-17)); here it is in all 216 Heidelberg
  genomes and only 13 others. Without it the screen detects 476 of 1,854 (26%).
- What is missed, in number of genomes: the `sul` genes 334, `tet(A)` 296, `dfrA1`, `dfrA12` and other `dfrA`
  alleles 82, `aph(3'')-Ib` 79, `aph(6)-Id` 78, `tet(B)` 62, `floR` 37, `aadA2` 31.
- NCBI also reports a resistance point mutation in 331 of the 675 genomes (327 of the 335 entries are in
  `gyrA`). A search for whole genes cannot see these.

None of the missed genes and alleles is among the 43 reference sequences that ever produced a hit. The
repository cannot show whether they were absent from the 75 queries or present and below the thresholds,
because the query file was not committed. The selection rule makes absence the likely reason: a CARD sequence
was kept only if its CARD entry names *Salmonella*, which in practice says where CARD's reference copy was
sequenced, not which genes circulate in *Salmonella*.

**6. "No resistance gene found" is wrong for at least 44 genomes.** Of the 336 genomes with no hit outside
the chromosomal block, NCBI also reports no acquired gene in 251 and reports at least one in 44 (most often
`dfrA`, `sul`, `tet(A)` and `aph(3'')-Ib`). For the other 41 the column is empty. Those 41 are all serovar
Typhi or Paratyphi A and all lack the `mds` block, the one thing NCBI reports for otherwise susceptible
genomes, so an empty cell most likely means that nothing was found; the repository cannot confirm it.

### C. Statistics built on those counts

**7. Both multidrug-resistance figures are artefacts.** The first classification looks up each matrix column
in a map keyed on the full FASTA header, while the columns are BLAST query identifiers (the header cut at the
first space). Nothing matches, every sequence falls into `Outros/Desconhecido`, every genome gets one class,
and MDR is 0%. The committed `classificacao_mdr.csv` is that table, and the same broken map produces the
single-bar chart of prevalence by drug class. The next cell re-keys the map on the ARO accession, which works,
and then counts every drug class CARD lists for every hit. The 336 genomes with nothing but the chromosomal
block all reach three classes, so MDR is 100%. The notebook's conclusions quote the 0% and never mention the
100%. Neither should be quoted. The three-class threshold is usually credited to
[Magiorakos *et al.* (2012)](https://doi.org/10.1111/j.1469-0691.2011.03570.x), whose definition is based on
susceptibility testing and whose scope excludes *Salmonella*; a figure derived from genes alone would have to
be labelled as predicted, and needs issues 1, 2 and 5 fixed first.

**8. The source comparison is 60% unclassified, on a count that is 77% chromosomal.** 433 of the 716 genomes
are in `Outros/Desconhecido`, more than the five named categories together: 146 had no isolation source, and
287 had one that the lookup table does not contain (`slaughterhouse` 24, `flock environment broiler (Gallus
gallus)` 20, `stool` 19, ...). The table has 24 entries, matched exactly and case-sensitively; they are the most frequent
sources of the full 4,783-record export, and only 11 of them occur in the cohort. The Kruskal–Wallis test runs
across all six groups, on the raw count of issue 1, with no post-hoc test. The cell's heading also announces a
comparison by year; only the source is tested.

### D. Cohort and metadata

**9. The cohort is the first 775 accessions, not a sample of what was available.** The export lists 4,563
records with an assembly and the Datasets table lists 4,561, but only 774 FASTA files were analysed. All 743
that can be identified from this repository (the 716 of the cohort and 27 committed files that failed the
quality criteria) sit in the first 775 rows of `data_summary.tsv`, which is sorted by accession. Accessions
are issued roughly in order of submission, so this is the older part of the collection: the latest submission
among them is from September 2023, and 2,391 of the listed assemblies are newer. How the 774 were chosen is
not recorded.

**10. The state ranking rests on a few genomes, some assigned to the wrong state.** 589 of the 716 records
give only `Brazil` as location. The other 127 are free text, which the notebook maps to states by looking for
each key of a ten-state dictionary anywhere inside the string. 117 get a state, and at least 8 of them get
the wrong one, because the keys include two-letter codes that also occur inside city names: `Fraiburgo, SC` is
counted as Goiás (`go`), `Paraiba` and `Curitiba` as Bahia (`ba`), `Ribeirao Preto` as Paraná (`pr`), and
`Mato Grosso do Sul` as Mato Grosso. The conclusion that Goiás has the highest mean rests on two genomes, one
of which is the Fraiburgo record.

**11. "Year" is not the year of isolation.** It is the year the record entered Pathogen Detection. The
temporal figure plots the mean count per genome against that year under a title that reads "2015 – 2026",
while the cohort has records from 2015 to 2023 only, and two genomes in each of the first and last years.

**12. Genotype is not phenotype.** No susceptibility data is used anywhere. The presence of a gene is a
statement about sequence, not about whether the isolate would be resistant in the laboratory. The notebook
says so itself.

### E. Reproducibility

**13. It does not run from a clone, and the saved notebook is not one clean run.**

- It is tied to Colab and to one Drive: `drive.mount`, `!pip`, `!apt-get` and `%cd` commands, every data path
  under `/content/drive/MyDrive/Colab Notebooks/ResistoMap/`, and a temporary BLAST folder under `/content/`.
- Seven cells are disabled by an opening `'''` that is never closed. Each is a syntax error (the saved output
  of the first shows it), so *Run all* stops there. One of them builds the CARD reference table that the BLAST
  and MDR cells need, and writes it to a different folder from the one those cells read.
- Execution counts are out of order and several cells keep outputs without a count, so the saved notebook is
  not the record of one top-to-bottom run.
- The inputs listed under [What is in this repository](#what-is-in-this-repository) are missing, and so are
  354 of the 716 cohort assemblies. The BLAST cell skips a genome whose file is missing without any message,
  and the matrix step then records it as carrying nothing.
- No environment file exists. Versions are visible only in saved installation logs: Python 3.13, Biopython
  1.88, pandas 2.2.3, numpy 2.4.6 and BLAST+ 2.12.0. The CARD version is not recorded at all.
- The return codes of `makeblastdb` and `blastn` are never checked, and one temporary output file is reused
  for every genome.
- The final "reproducibility audit" cell checks that 16 files exist on the author's Drive and prints their
  row counts. It compares nothing, so it passes as long as the files are there. Seven of the 16 are not in
  this repository.

---

## Reproducing it

**The review** runs from a clone with no installation:

```
python3 audit/check_readme_numbers.py
```

**The notebook** as committed runs only on the author's Drive. Re-running the analysis would take:

1. `NCBI dataset isolates.csv`: the isolate browser export from NCBI Pathogen Detection, *Salmonella
   enterica*, location Brazil.
2. The 774 assemblies the notebook was run on, from NCBI Datasets. The 716 of the cohort are listed in column
   `Arquivo` of `2_inclusão_exclusão/inclusão_exclusão.csv`; 362 of them are in `Data/`. The 58 that failed
   the quality criteria are not listed anywhere (27 of them are among the committed files).
3. CARD's `aro_index.tsv` and `nucleotide_fasta_protein_homolog_model.fasta` from
   <https://card.mcmaster.ca/download>, then the disabled reference-builder cell re-enabled to produce
   `referencia_card_salmonella.csv` and `referencia_card_completa.csv`, and its output moved into the
   `Referências CARD/` subfolder the later cells read.
4. BLAST+ (2.12.0 in the original run) and Python 3.13 with Biopython, pandas, numpy, scipy, matplotlib,
   seaborn, networkx and scikit-learn.
5. The Colab-only cell removed, the other disabled cells deleted, and every `/content/...` path replaced by a
   local one.
6. Every cohort FASTA in place before the BLAST cell runs, because a missing file is skipped silently.

The notebook records no run time.

---

## What the rewrite will change

This repository is discontinued. The analysis will be rewritten from scratch in
[ResistoMapBr](https://github.com/Nathanamarante/ResistoMapBr), as a reproducible pipeline built milestone by
milestone. As of December 2026 that work has not started. The design planned for it:

- **AMRFinderPlus as the caller**, with the Reference Gene Catalog and the `--organism Salmonella` option, so
  that allele naming, point mutations and the handling of intrinsic genes come from a curated source instead
  of from a BLAST identity threshold. This is the method the first README announced and this
  repository never implemented. The BLAST screen will be kept as a second, independent method, and the
  agreement between the two reported as a result in its own right.
- **Nextflow + containers**, with every tool and every database version pinned and recorded in the run
  manifest.
- **A declared cohort**: export date, filters and accession list versioned in the repository, data downloaded
  by the pipeline rather than committed.
- **Tests and continuous integration**, with a small test cohort that runs in minutes.
- **Named analysis decisions**: acquired determinants only for counts, one call per locus, an explicit and
  labelled definition of predicted MDR, collection date rather than creation date, and location normalised or
  dropped.

---

## Course, authorship and credits

Final project for **Ambientes de Computação** (Computing Environments), a graduate course of the
Bioinformatics programme at the Universidade Federal de Minas Gerais (UFMG), taken as a non-degree student in
September and October 2026.

Every commit in this repository was made by **Nathan Bryce Amarante de Sá**
([@Nathanamarante](https://github.com/Nathanamarante)), Biomedical Sciences graduate and MSc student in
Bioinformatics at UFMG.

---

## References

**Software and data used by the notebook**

- Camacho C. *et al.* (2009) BLAST+: architecture and applications. *BMC Bioinformatics* 10:421.
  <https://doi.org/10.1186/1471-2105-10-421>
- Cock P. J. A. *et al.* (2009) Biopython: freely available Python tools for computational molecular biology
  and bioinformatics. *Bioinformatics* 25:1422–1423. <https://doi.org/10.1093/bioinformatics/btp163>
- Alcock B. P. *et al.* (2023) CARD 2023: expanded curation, support for machine learning, and resistome
  prediction at the Comprehensive Antibiotic Resistance Database. *Nucleic Acids Research* 51:D690–D699.
  <https://doi.org/10.1093/nar/gkac920>
- NCBI Pathogen Detection. <https://www.ncbi.nlm.nih.gov/pathogens/>

**Cited in the review; not used by the notebook**

- Feldgarden M. *et al.* (2021) AMRFinderPlus and the Reference Gene Catalog facilitate examination of the
  genomic links among antimicrobial resistance, stress response, and virulence. *Scientific Reports* 11:12728.
  <https://doi.org/10.1038/s41598-021-91456-0>. Cited because NCBI computes the `AMR genotypes` column with
  it.
- Magiorakos A.-P. *et al.* (2012) Multidrug-resistant, extensively drug-resistant and pandrug-resistant
  bacteria: an international expert proposal for interim standard definitions for acquired resistance.
  *Clinical Microbiology and Infection* 18:268–281. <https://doi.org/10.1111/j.1469-0691.2011.03570.x>
- Magnet S., Courvalin P., Lambert T. (1999) Activation of the cryptic *aac(6')-Iy* aminoglycoside resistance
  gene of *Salmonella* by a chromosomal deletion generating a transcriptional fusion. *Journal of
  Bacteriology* 181:6650–6655. <https://doi.org/10.1128/jb.181.21.6650-6655.1999>
- Rehman M. A. *et al.* (2017) First detection of a fosfomycin resistance gene, *fosA7*, in *Salmonella
  enterica* serovar Heidelberg isolated from broiler chickens. *Antimicrobial Agents and Chemotherapy*
  61:e00410-17. <https://doi.org/10.1128/AAC.00410-17>

---

## Licence and data terms

No licence file has been added yet, so default copyright applies: the code may be read, but not reused.

The data redistributed here is not the author's: the assemblies and the isolate metadata come from NCBI, and
the reference sequences and the derived metadata table come from CARD, which distributes its data under
[its own terms](https://card.mcmaster.ca/about). Both are cited above.
