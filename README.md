# ResistoMap

**Screening antimicrobial resistance genes in 716 publicly available *Salmonella enterica* genomes from Brazil.**

![Python](https://img.shields.io/badge/Python-3.13-3776AB?logo=python&logoColor=white)
![Jupyter](https://img.shields.io/badge/Jupyter-Google%20Colab-F37626?logo=jupyter&logoColor=white)
![BLAST+](https://img.shields.io/badge/BLAST%2B-2.12.0-005571)
![Status](https://img.shields.io/badge/status-discontinued%2C%20rewrite%20planned-lightgrey)

🇧🇷 [Leia em português](README.pt.md)

> **Read this first.** This project is **discontinued** and this repository will not be updated. It is the
> **coursework version**, kept public as a record of where the work started. It runs end to end on the author's
> Google Drive and the numbers below are the numbers it produced — but several of them are wrong, and the
> section [Known issues](#known-issues) says exactly which ones, why, and how far off they are. The analysis
> will be rewritten from scratch in [ResistoMapBr](https://github.com/Nathanamarante/ResistoMapBr); as of December 2026 that rewrite has not started.

---

## Contents

- [What this project does](#what-this-project-does)
- [What is in this repository](#what-is-in-this-repository)
- [Data](#data)
- [Method, as implemented](#method-as-implemented)
- [Results, as produced](#results-as-produced)
- [Known issues](#known-issues)
- [Reproducing it](#reproducing-it)
- [What the rewrite will change](#what-the-rewrite-will-change)
- [Course, authorship and credits](#course-authorship-and-credits)
- [References](#references)
- [Licence and data terms](#licence-and-data-terms)

---

## What this project does

Antimicrobial resistance (AMR) is a public health problem that is now routinely tracked through genome
surveillance: public databases hold tens of thousands of assembled bacterial genomes with their metadata, and
the resistance genes they carry can be read directly from the sequence. *Salmonella enterica* is one of the
leading causes of foodborne disease worldwide, and Brazil contributes a substantial number of isolates from
poultry, meat, water and clinical sources.

This project asks a narrow question of that public data:

> Among assembled *S. enterica* genomes deposited from Brazil, which resistance determinants are present, how
> often, and do isolates from different sources carry different numbers of them?

It does so in a single Jupyter notebook that downloads nothing at run time: it reads a fixed cohort of
assemblies, computes assembly quality metrics, applies inclusion criteria, screens each genome by local
BLASTn against a subset of the CARD reference sequences, builds a genome × gene presence/absence matrix and
runs descriptive statistics, a non-parametric group comparison, a Jaccard co-occurrence clustering, a
co-occurrence network and a PCA.

It was written as a final project for a graduate-level course and is deliberately kept at that scope. It is
**not** a validated AMR genotyping tool — for that, use
[AMRFinderPlus](https://github.com/ncbi/amr), [ResFinder](https://cge.food.dtu.dk/services/ResFinder/) or
[RGI](https://github.com/arpcard/rgi).

---

## What is in this repository

```
ResistoMap/
├── ResistoMap.ipynb                  # the whole project: 84 cells, Portuguese, written for Google Colab
├── README.md / README.pt.md          # this file
└── Data/ResistoMap/
    ├── CARD Dataset (Referência)/
    │   ├── [ARO_*]-*.fasta                   # 8 single-gene CARD downloads (6 ARO entries)
    │   └── Metadados CARD final/
    │       └── metadados_card_final.csv      # 13 ARO entries: gene family, drug class, mechanism
    └── NCBI Salmonella Enterica/data_arquivos/
        ├── GCA_*_genomic.fna                 # 389 of the 774 downloaded assemblies
        ├── data_summary.tsv                  # NCBI Datasets assembly report (4,561 rows)
        ├── 2_inclusão_exclusão/              # 716 genomes that passed the inclusion criteria, with metadata
        ├── 3_padronizacao/                   # taxon names standardised
        ├── 5_remoção_duplicatas/             # cohort after duplicate removal (no duplicates were found)
        ├── 6_genes_resistencia/              # 8,557 BLASTn hits that passed the identity/coverage filters
        ├── 8_analises_estatisticas/          # Jaccard co-occurrence matrix (33 × 33)
        ├── 9_analises_avancadas/             # MDR classification table
        └── 10_visualizacao_resultados/       # 4 output figures
```

Intermediate tables that the notebook writes to Google Drive but that were never committed: the assembly QC
metrics, the isolation-source standardisation, the presence/absence matrix, the gene prevalence table, the PCA
coordinates. The two inputs the pipeline cannot run without — the NCBI Pathogen Detection isolate export and
the full CARD `nucleotide_fasta_protein_homolog_model.fasta` / `aro_index.tsv` — are **not** in the repository
either. See [Reproducing it](#reproducing-it).

---

## Data

| Source | What was taken | Where it is used |
|---|---|---|
| [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/) | isolate browser export, 4,783 Brazilian *S. enterica* records: BioSample, assembly accession, serovar, location, isolation source, creation date, and NCBI's own AMR genotype calls | cohort definition and all metadata |
| [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/) | 774 genome assemblies (FASTA) for those records | assembly QC and BLAST target |
| [CARD](https://card.mcmaster.ca/) | `aro_index.tsv` + the protein homolog model nucleotide FASTA; filtered down to the 75 sequences annotated for *Salmonella* | BLAST query set and gene annotation |

The cohort was frozen in November 2026. Neither the database versions nor the export date are recorded
anywhere in the code — one of the issues listed below.

**Why only *S. enterica*, and only Brazil.** The repository description previously announced a comparison
between *S. enterica* and *S. bongori*; that comparison was never implemented. The implemented cohort is
Brazilian *S. enterica* only. *S. bongori* has two orders of magnitude fewer public genomes, and a fair
comparison would have needed a sampling design the course project did not have time for.

---

## Method, as implemented

```
NCBI isolate export (4,783 records)         CARD (protein homolog model)
            │                                          │
            │  774 assemblies downloaded               │  filter to sequences annotated
            ▼                                          ▼  for Salmonella → 75 sequences
   assembly QC from FASTA                              │
   (contigs, total length, N50, GC, Ns)                │
            │                                          │
            ▼                                          │
   inclusion criteria ──► 716 genomes ──────────► BLASTn, per genome
            │                                     ≥95% identity, ≥90% query coverage
            │                                          │
            │                                          ▼
            │                                  8,557 passing hits
            │                                          │
            └──────────────┬───────────────────────────┘
                           ▼
          presence/absence matrix 716 × 43
                           │
   ┌───────────────┬───────┴────────┬──────────────────┐
   ▼               ▼                ▼                  ▼
 prevalence   Kruskal–Wallis    Jaccard            PCA on the
 per gene     by isolation      co-occurrence      binary matrix
              source            + clustering
```

**Inclusion criteria (all required).** Organism group contains *Salmonella enterica*; location contains
Brazil; total assembly length between 3.5 and 6.0 Mb; at least one contig. **Quality criteria (all required
as well).** N50 ≥ 50 kb; fewer than 500 contigs; fewer than 1,000 ambiguous bases. Duplicates were to be
resolved per BioSample, keeping the assembly with the best N50 and contig count — in this cohort no duplicate
was found.

774 assemblies → 774 passed the mandatory criteria → 716 passed the quality criteria. That is the cohort used
everywhere below.

**Screening.** For each of the 716 genomes, a BLAST nucleotide database is built from the assembly and the 75
CARD sequences are queried against it; hits are kept at ≥95% identity and ≥90% query coverage. A hit is
recorded as presence of that reference sequence in that genome. Multiple hits of the same sequence in one
genome collapse to 1.

---

## Results, as produced

| | |
|---|---|
| Genomes screened | 716 |
| BLASTn hits passing the filters | 8,557 |
| Distinct CARD reference sequences detected | 43 |
| Reference sequences per genome | mean 10.1, median 9, range 4–24 |
| Isolates with no non-intrinsic determinant detected | 338 of 716 |

![Top 20 most prevalent reference sequences](Data/ResistoMap/NCBI%20Salmonella%20Enterica/data_arquivos/10_visualizacao_resultados/prevalencia_barras_genes.png)

The figure is also the clearest illustration of what is wrong with the analysis. The eight bars at the top —
`AAC(6')-Iaa`, `AAC(6')-Iy`, `sdiA`, `MdtK`, `mdsA`, `golS`, `mdsB`, `mdsC` — are **intrinsic chromosomal**
genes of *S. enterica*: an efflux system and its regulators. Finding them in ~100% of *Salmonella* genomes is
the expected result, not a finding, and they account for 8 of the mean 10.1 "resistance genes per genome". The
four `aadA2x` bars of identical height are **one** locus matched by four alleles, and so are the six visible
`TEM-*` bars (there are nine in the data, all hitting the same 71 genomes).

Below the intrinsic block, the acquired determinants the screen did detect, by number of genomes:
`FosA7` 229 (32.0%), `CMY-23` 187 (26.1%), the `aadA` group 91 (12.7%), the `TEM` group 71 (9.9%), `QnrB5` 52
(7.3%), the `CTX-M` group 31 (4.3%), and in single digits `dfrA8` (12), the `MCR-1` group (10) and
`AAC(6')-Ib` (7).

**Group comparison.** Counting reference sequences per genome across the six standardised isolation-source
categories, a Kruskal–Wallis test rejects equality of distributions (H = 115.9, p = 2.3 × 10⁻²³, n = 716).
Food (meat and processed products) had the highest mean count (12.3, n = 55) and clinical isolates the lowest
(8.1, n = 112). Two things limit what this can mean: the count is dominated by intrinsic genes, so it compares
genome content more than resistance, and 433 of the 716 genomes sit in the `Outros/Desconhecido` category
(issue 8). It should be re-run on acquired determinants only, and on classified isolates only.

**Multidrug resistance.** The notebook reports 0% MDR in one cell and 100% MDR in the next. Both are
artefacts. See issue 5.

Three further figures are committed — a dendrogram of 100 sampled genomes, a geographic distribution and a
temporal trend. The last two rest on metadata too weak to support them (issues 6 and 7) and are kept only as a
record of what was produced.

---

## Known issues

These were found by auditing the committed outputs against NCBI's own AMRFinderPlus calls, which travel in the
same isolate export (column `AMR genotypes`, populated for 675 of the 716 genomes). Nothing here is
hypothetical: each item is reproducible from the files in this repository.

**1. Intrinsic genes are counted as resistance.** Eight of the mean 10.1 determinants per genome are
chromosomal genes every *S. enterica* carries. Any statement about "AMR burden" built on the raw count is
mostly a statement about the *Salmonella* core genome. Intrinsic and acquired determinants must be separated
before any count is reported.

**2. Alleles of one gene are counted as separate genes.** The 43 "distinct genes" collapse to at most **19**
distinct detection patterns. Nine `blaTEM` alleles match exactly the same 71 genomes; four `aadA` alleles the
same 91; four `blaCTX-M` alleles the same 31; three `mcr-1` alleles the same 10; five more `blaCTX-M` alleles
the same 2. Deduplication to one call per locus is required.

**3. The allele labels are wrong.** At 95% identity, BLAST cannot separate alleles that differ by a handful of
bases, so it reports whichever reference sequence scores highest. Compared with AMRFinderPlus on the same
assemblies: `CMY-23` is `blaCMY-2` (187 genomes in both), `CTX-M-4/5/6/7` is `blaCTX-M-2` (31 in both),
`QnrB5` is `qnrB19` (52 in both), `MCR-1.6/1.19/1.23` is `mcr-1.1` (10 in both), and `aadA21–24` is
`aadA1`/`aadA2`. The gene *families* are right; the allele names in every table and figure are not.

**4. The query set is far too small, so most resistance is invisible.** Restricting CARD to its 75
*Salmonella*-annotated sequences leaves out the mobile determinants that actually circulate. Measured at gene
family level against the AMRFinderPlus calls for the same 675 genomes, this screen recovers **692 of 2,064
acquired determinants — 33.5%**. The largest misses: `tet(A)` in 296 genomes, the `sul` group in 334,
`aph(3'')-Ib` in 79, `aph(6)-Id` in 78, `tet(B)` in 62, the `dfrA` group in 82, `floR` in 37 — none of which
is ever searched for. 338 genomes come out of this screen with no acquired determinant at all. Of those,
AMRFinderPlus also finds none in 251 — the screen is right about them — finds at least one in 46, and has no
`AMR genotypes` entry for the remaining 41, so they cannot be checked either way.

**5. Both multidrug-resistance numbers are artefacts.** The drug-class map is keyed on a `fasta_header` column
that does not match the matrix column names, so every gene falls through to `Outros/Desconhecido`: the
committed `classificacao_mdr.csv` has `N_Classes_Resistentes = 1` for all 716 genomes and the prevalence-by-class
chart is a single bar at 100%. The next cell re-keys the map on the ARO accession, which works, but then
counts every class of every gene — including the intrinsic efflux system, which alone spans several classes —
and returns MDR = 100%. Neither 0% nor 100% should be quoted. A defensible figure needs issues 1, 2 and 4
fixed first, and an explicit MDR definition (three or more classes, acquired determinants only, following
[Magiorakos *et al.*, 2012](https://doi.org/10.1111/j.1469-0691.2011.03570.x)).

**6. "Year" is not the year of isolation.** It is the first four characters of the NCBI record's `Create
date`, i.e. when the record entered the database. The temporal figure therefore shows deposition activity, not
AMR over time.

**7. The geographic analysis rests on 18% of the cohort.** 589 of the 716 records carry only `Brazil` as
location; the remaining 127 carry free-text strings that were never normalised (`Brazil:Sao Paulo, Sao Paulo`,
`Brazil: Sao Paulo`, `Brazil:Sao Paulo` are three distinct values in the table). State-level conclusions — for
instance that Goiás has the highest mean gene count — are drawn from a handful of records each and should be
removed rather than re-run.

**8. The source comparison is 60% unclassified.** The isolation-source standardisation maps NCBI's free text
onto six categories through a hand-written lookup table. Anything not in the table falls into
`Outros/Desconhecido`, and that is where **433 of the 716 genomes** end up — more than the five named
categories put together. The Kruskal–Wallis test is run across all six, so the largest group in it is the one
with no meaning. The test should be re-run on the classified isolates only, and the lookup table extended
until the unclassified share is small enough to report.

**9. Genotype is not phenotype.** No susceptibility testing data is used anywhere. The presence of a gene is a
statement about sequence, not about whether the isolate would be resistant in the laboratory, let alone in a
patient.

**10. It does not run from a clone.** All paths are absolute Google Drive paths; several cells are disabled by
wrapping them in `'''`, which also breaks *Run all*; 389 of the 716 assemblies and none of the two required
input tables are in the repository; no environment file pins any version, and the BLAST and CARD versions used
are not recorded. The "reproducibility audit" cell at the end only checks that files exist on the author's
Drive — it cannot fail for anyone else, and passing it means nothing.

---

## Reproducing it

The notebook as committed will not run anywhere but the author's Drive. To re-run the analysis you would need:

1. `NCBI dataset isolates.csv` — the isolate browser export from NCBI Pathogen Detection, filtered to
   *Salmonella enterica*, location Brazil.
2. The genome assemblies for those records, from NCBI Datasets (389 of the 716 are in `Data/`).
3. CARD's `aro_index.tsv` and `nucleotide_fasta_protein_homolog_model.fasta` from
   <https://card.mcmaster.ca/download>, plus the derived `referencia_card_salmonella.csv` that the first,
   now-disabled, section of the notebook builds.
4. BLAST+ (`apt-get install ncbi-blast+`; 2.12.0 in the original run) and Python 3.13, the Colab runtime at the
   time, with Biopython, pandas,
   numpy, scipy, matplotlib, seaborn, networkx and scikit-learn.
5. Every `/content/drive/MyDrive/Colab Notebooks/ResistoMap/...` path rewritten to a local path.

Expect a few hours of BLAST on 716 genomes on a single machine.

---

## What the rewrite will change

This repository is discontinued. The analysis will be rewritten from scratch in
[ResistoMapBr](https://github.com/Nathanamarante/ResistoMapBr), as a reproducible pipeline built milestone by milestone. As of December 2026 that work
has not started. The design planned for it:

- **AMRFinderPlus as the caller**, with the Reference Gene Catalog and the `--organism Salmonella` option, so
  that allele naming, point mutations and the intrinsic/acquired distinction come from a curated source
  instead of from a BLAST identity threshold. The BLAST screen will be kept as a second, independent method,
  and the agreement between the two reported as a result in its own right.
- **Nextflow + containers**, with every tool and every database version pinned and recorded in the run
  manifest.
- **A declared cohort**: export date, filters and accession list versioned in the repository, data downloaded
  by the pipeline rather than committed.
- **Tests and continuous integration**, with a small test cohort that runs in minutes.
- **Named analysis decisions**: acquired determinants only for counts, one call per locus, an explicit MDR
  definition, collection date rather than creation date, and location normalised or dropped.

---

## Course, authorship and credits

Final project for **Ambientes de Computação** (Computing Environments), a graduate course of the
Bioinformatics programme at the Universidade Federal de Minas Gerais (UFMG), taken as a non-degree student in
September and October 2026.

Every commit in this repository was made by **Nathan Bryce Amarante de Sá**
([@Nathanamarante](https://github.com/Nathanamarante)) — Biomedical Sciences graduate, MSc student in
Bioinformatics at UFMG.

---

## References

- Feldgarden M. *et al.* (2021) AMRFinderPlus and the Reference Gene Catalog facilitate examination of the
  genomic links among antimicrobial resistance, stress response, and virulence. *Scientific Reports* 11:12728.
  <https://doi.org/10.1038/s41598-021-91456-0>
- Alcock B. P. *et al.* (2023) CARD 2023: expanded curation, support for machine learning, and resistome
  prediction at the Comprehensive Antibiotic Resistance Database. *Nucleic Acids Research* 51:D690–D699.
  <https://doi.org/10.1093/nar/gkac920>
- Camacho C. *et al.* (2009) BLAST+: architecture and applications. *BMC Bioinformatics* 10:421.
  <https://doi.org/10.1186/1471-2105-10-421>
- Cock P. J. A. *et al.* (2009) Biopython: freely available Python tools for computational molecular biology
  and bioinformatics. *Bioinformatics* 25:1422–1423. <https://doi.org/10.1093/bioinformatics/btp163>
- Magiorakos A.-P. *et al.* (2012) Multidrug-resistant, extensively drug-resistant and pandrug-resistant
  bacteria: an international expert proposal for interim standard definitions for acquired resistance.
  *Clinical Microbiology and Infection* 18:268–281. <https://doi.org/10.1111/j.1469-0691.2011.03570.x>
- NCBI Pathogen Detection. <https://www.ncbi.nlm.nih.gov/pathogens/>

---

## Licence and data terms

No licence file has been added yet, so default copyright applies: the code may be read, but not reused.

The data redistributed here is not the author's: the assemblies and the isolate metadata come from NCBI, and
the reference sequences and the derived metadata table come from CARD, which distributes its data under
[its own terms](https://card.mcmaster.ca/about). Both are cited above.
