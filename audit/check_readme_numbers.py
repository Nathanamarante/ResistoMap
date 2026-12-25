#!/usr/bin/env python3
"""Recompute the numbers the README quotes that the notebook itself never prints.

Standard library only (Python 3.8+). Run from anywhere:

    python3 audit/check_readme_numbers.py

Two tables are read, both written by ResistoMap.ipynb and committed under
Data/ResistoMap/NCBI Salmonella Enterica/data_arquivos/:

    5_remoção_duplicatas/remoção_duplicatas.csv   the 716-genome cohort with its NCBI metadata
    6_genes_resistencia/genes_resistência.csv     the BLASTn rows that passed the notebook's filters

Sections 1 to 3 use nothing else. Section 4 uses the `AMR genotypes` column of the cohort
table. That column is not a result of this project and the notebook never reads it: it
arrives with the NCBI Pathogen Detection isolate export and holds the AMRFinderPlus calls
that NCBI computes for every assembly it processes
(https://ftp.ncbi.nlm.nih.gov/pathogen/ReadMe.txt). It is used here, after the fact, as an
outside reference for what the notebook's BLAST screen found and what it missed.
AMRFinderPlus itself was never run in this project.

This script was written in December 2026, after the course project was finished.
"""
import csv
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "Data" / "ResistoMap" / "NCBI Salmonella Enterica" / "data_arquivos"

# The eight CARD reference sequences that are chromosomal genes of S. enterica (README, issue 1).
INTRINSIC_BLAST = ["AAC(6')-Iaa", "AAC(6')-Iy", "sdiA", "MdtK", "mdsA", "mdsB", "mdsC", "golS"]
# The same block as it appears in NCBI's column (NCBI reports only these two of them).
INTRINSIC_NCBI = {"mdsA", "mdsB"}


def one(pattern):
    """Find one committed table by pattern, so accented folder names are never typed."""
    hits = sorted(DATA.glob(pattern))
    if len(hits) != 1:
        raise SystemExit(f"expected exactly one file for {pattern}, found {len(hits)}")
    return hits[0]


def read(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def group(label, apart=()):
    """Collapse an allele label to a gene group, the same way on both sides.

    TEM-103, blaTEM-1 -> tem       CTX-M-4, blaCTX-M-2 -> ctx-m     aadA21, aadA1 -> aada
    QnrB5, qnrB19 -> qnrb          Sent_cmlA, cmlA1 -> cmla          dfrA8, dfrA12 -> dfra
    AAC(6')-Ib11, AAC(6')-Ib-cr8, aac(6')-Ib' -> aac(6')-ib          tet(A) -> tet(a)

    This is deliberately generous to the BLAST screen: any aadA allele counts as a match for
    any other. Groups named in `apart` keep their gene number (sul1 / sul2, mcr-1 / mcr-9,
    fosA3 / fosA7), which is the stricter reading.
    """
    g = label.strip()
    if g.startswith("Sent_"):
        g = g[5:]
    g = g.lower()
    if g.startswith("bla"):
        g = g[3:]
    g = g.rstrip("'")
    g = re.sub(r"-cr\d*$", "", g)
    base = re.sub(r"-?\d+(\.\d+)?[a-z]?$", "", g).rstrip("-")
    if base in apart:
        return re.sub(r"\.\d+$", "", g)
    return base


def allele(label):
    """Exact allele label, only made comparable (case, `bla` and `Sent_` prefixes)."""
    g = label.strip()
    if g.startswith("Sent_"):
        g = g[5:]
    g = g.lower()
    return g[3:] if g.startswith("bla") else g


def title(text):
    print()
    print("=" * 78)
    print(text)
    print("=" * 78)


def pct(a, b):
    return f"{100 * a / b:.1f}%"


def ranked(counter, n=None):
    """Most frequent first; ties in alphabetical order, so the output never changes between runs."""
    return sorted(counter.items(), key=lambda kv: (-kv[1], str(kv[0])))[:n]


# ----------------------------------------------------------------------------- load
cohort = read(one("5_*/*.csv"))
blast_rows = read(one("6_*/*.csv"))
genomes = [r["BioSample"] for r in cohort]
meta = {r["BioSample"]: r for r in cohort}

hits = defaultdict(set)          # genome -> short reference names detected
best = defaultdict(dict)         # reference -> genome -> best identity
pairs = set()
for r in blast_rows:
    ref = r["CARD_ID_Sequencia"].split("|")[-1]
    hits[r["BioSample"]].add(ref)
    pairs.add((r["BioSample"], r["CARD_ID_Sequencia"]))
    ident = float(r["Identidade_Seq"])
    best[ref][r["BioSample"]] = max(ident, best[ref].get(r["BioSample"], 0.0))

carriers = defaultdict(set)      # reference -> genomes
for g, refs in hits.items():
    for ref in refs:
        carriers[ref].add(g)

# ----------------------------------------------------------------------------- 1
title("1. THE BLAST TABLE (6_genes_resistencia)")
print(f"rows                                         {len(blast_rows)}")
print(f"distinct genome x reference pairs            {len(pairs)}")
print(f"rows with 'coverage' above 100%              "
      f"{sum(float(r['Cobertura_Seq']) > 100 for r in blast_rows)}")
print(f"genomes with at least one row                {len(hits)} of {len(genomes)}")
print(f"distinct reference sequences                 {len(carriers)}")
per_genome = [len(hits[g]) for g in genomes]
print(f"references per genome                        mean {statistics.mean(per_genome):.2f}, "
      f"median {statistics.median(per_genome):g}, range {min(per_genome)}-{max(per_genome)}")

patterns = defaultdict(list)     # identical genome set -> references
for ref, gs in carriers.items():
    patterns[frozenset(gs)].append(ref)
ordered = sorted(patterns.items(), key=lambda kv: (-len(kv[0]), sorted(kv[1])))
print(f"distinct detection patterns                  {len(patterns)}")
print()
print("genomes  best identity (min-max; genomes at 100%)   reference sequences sharing the pattern")
for gs, refs in ordered:
    idents = [max(best[ref][g] for ref in refs) for g in gs]
    full = sum(i == 100.0 for i in idents)
    print(f"{len(gs):7d}  {min(idents):6.2f}-{max(idents):6.2f}; {full:3d} at 100%            "
          f"{', '.join(sorted(refs))}")

# ----------------------------------------------------------------------------- 2
title("2. THE CHROMOSOMAL BLOCK (README issue 1)")
intrinsic = set(INTRINSIC_BLAST)
n_intr = [len(hits[g] & intrinsic) for g in genomes]
print(f"mean chromosomal references per genome       {statistics.mean(n_intr):.2f} of "
      f"{statistics.mean(per_genome):.2f} ({pct(sum(n_intr), sum(per_genome))})")
for ref in INTRINSIC_BLAST:
    print(f"   {ref:13s} {len(carriers[ref]):4d} genomes ({pct(len(carriers[ref]), len(genomes))})")
mds = {"mdsA", "mdsB", "mdsC", "golS"}
without = [g for g in genomes if not hits[g] & mds]
print(f"genomes with none of mdsA/mdsB/mdsC/golS     {len(without)}")
print("   their serovar, as given in the export:    "
      + ", ".join(f"{k or '(blank)'} {v}" for k, v in
                  ranked(Counter(meta[g]["Serovar"] for g in without))))
only_block = [g for g in genomes if not hits[g] - intrinsic]
print(f"genomes with nothing outside the block       {len(only_block)} of {len(genomes)} "
      f"({pct(len(only_block), len(genomes))})")

# ----------------------------------------------------------------------------- 3
title("3. THE COHORT TABLE (5_remocao_duplicatas)")
print(f"genomes                                      {len(cohort)}")
loc = Counter(r["Location"] for r in cohort)
print(f"Location is exactly 'Brazil'                 {loc['Brazil']}")
print(f"Location is anything else                    {len(cohort) - loc['Brazil']} "
      f"({pct(len(cohort) - loc['Brazil'], len(cohort))}), {len(loc) - 1} distinct strings")
print(f"Year equals the first 4 characters of 'Create date' in "
      f"{sum(r['Year'] == r['Create date'][:4] for r in cohort)} of {len(cohort)} rows")
print("genomes per Year                             "
      + ", ".join(f"{y}: {n}" for y, n in sorted(Counter(r["Year"] for r in cohort).items())))
print("standardised isolation source:")
for src, n in ranked(Counter(r["Fonte_Padronizada"] for r in cohort)):
    print(f"   {src:30s} {n:4d} ({pct(n, len(cohort))})")
unknown = sum(r["Fonte_Padronizada"] == "Outros/Desconhecido"
              and r["Fonte_Original"] == "Desconhecido" for r in cohort)
other = sum(r["Fonte_Padronizada"] == "Outros/Desconhecido" for r in cohort) - unknown
print(f"   of 'Outros/Desconhecido': {unknown} had no isolation source at all, "
      f"{other} had one that is not in the lookup table")
print("   most frequent sources left unclassified:  "
      + ", ".join(f"{k} {n}" for k, n in ranked(Counter(
          r["Fonte_Original"] for r in cohort
          if r["Fonte_Padronizada"] == "Outros/Desconhecido"
          and r["Fonte_Original"] != "Desconhecido"), 5)))
fasta = {p.name for p in DATA.glob("*.fna")}
in_cohort = fasta & {r["Arquivo"] for r in cohort}
print(f"assembly FASTA files in the repository       {len(fasta)}; "
      f"{len(in_cohort)} belong to the cohort, {len(fasta) - len(in_cohort)} do not")

summary_path = DATA / "data_summary.tsv"
with open(summary_path, encoding="utf-8-sig", newline="") as fh:
    summary = list(csv.DictReader(fh, delimiter="\t"))
accessions = [r["Assembly Accession"] for r in summary]
known = {r["Assembly_ID"] for r in cohort} | {"_".join(n.split("_")[:2]) for n in fasta}
rows = sorted(accessions.index(a) + 1 for a in known)
latest = max(summary[i - 1]["Submission Date"] for i in rows)
print(f"data_summary.tsv                             {len(summary)} assemblies, "
      f"sorted by accession: {accessions == sorted(accessions)}")
print(f"assemblies identifiable from this repository {len(known)} "
      f"(cohort plus committed FASTA); they sit in rows {rows[0]}-{rows[-1]} of that table")
print(f"   latest submission date among them         {latest}; "
      f"{sum(r['Submission Date'] > latest for r in summary)} listed assemblies are newer")

# ----------------------------------------------------------------------------- 4
title("4. COMPARISON WITH THE `AMR genotypes` COLUMN (NCBI's AMRFinderPlus calls)")
ncbi = {}                        # genome -> list of (name, tag)
for r in cohort:
    field = r["AMR genotypes"].strip()
    if field:
        ncbi[r["BioSample"]] = [tuple(tok.split("=")) for tok in field.split(",")]
compared = [g for g in genomes if g in ncbi]
tags = Counter(tag for toks in ncbi.values() for _, tag in toks)
print(f"genomes with a non-empty column              {len(compared)} of {len(genomes)}")
print("entries by tag                               "
      + ", ".join(f"{t} {n}" for t, n in ranked(tags)))
print(f"genomes with at least one POINT entry        "
      f"{sum(any(t == 'POINT' for _, t in ncbi[g]) for g in compared)} "
      f"(point mutations; outside what a gene-presence screen can see)")
print("POINT entries by gene                        "
      + ", ".join(f"{k} {n}" for k, n in ranked(Counter(
          name.split("_")[0] for toks in ncbi.values() for name, t in toks if t == "POINT"
      ))))


def ncbi_set(g, key, complete_only=False, drop=()):
    out = set()
    for name, tag in ncbi.get(g, ()):
        if tag == "POINT" or name in INTRINSIC_NCBI:
            continue
        if complete_only and tag != "COMPLETE":
            continue
        k = key(name)
        if k not in drop:
            out.add(k)
    return out


def blast_set(g, key, drop=()):
    return {key(ref) for ref in hits[g] - intrinsic} - set(drop)


def concordance(label, key, complete_only=False, drop=()):
    total = found = extra = 0
    for g in compared:
        n, b = ncbi_set(g, key, complete_only, drop), blast_set(g, key, drop)
        total += len(n)
        found += len(n & b)
        extra += len(b - n)
    print(f"   {label:62s} {found:4d} of {total:4d} = {pct(found, total):>5s}; "
          f"BLAST-only {extra}")
    return found, total


print()
print("Acquired determinants NCBI reports, and how many the BLAST screen also has")
print("(one determinant = one gene group in one genome; chromosomal block and POINT excluded):")
concordance("primary: gene groups, every non-POINT entry", group)
concordance("NCBI entries tagged COMPLETE only", group, complete_only=True)
strict = ("sul", "mcr", "fosa")
concordance("sul1/2/3, mcr-1/9 and fosA3/7 kept apart", lambda x: group(x, strict))
concordance("fosA7 left out on both sides (chromosomal in Heidelberg)",
            lambda x: group(x, strict), drop=("fosa7",))
concordance("exact allele label required", allele)

both = defaultdict(lambda: [set(), set()])
for g in compared:
    for name, tag in ncbi[g]:
        if tag != "POINT" and name not in INTRINSIC_NCBI:
            both[group(name)][0].add(name)
    for ref in hits[g] - intrinsic:
        both[group(ref)][1].add(ref)
print()
print("How labels fall into gene groups (groups seen on both sides):")
for k in sorted(both):
    n, b = both[k]
    if n and b:
        print(f"   {k:11s} NCBI: {', '.join(sorted(n))}  |  BLAST: {', '.join(sorted(b))}")
print("Groups NCBI reports that have no BLAST hit in any genome: "
      + ", ".join(sorted(k for k, (n, b) in both.items() if n and not b)))
print("Groups with a BLAST hit that NCBI never reports: "
      + (", ".join(sorted(k for k, (n, b) in both.items() if b and not n)) or "none"))

missed = Counter()
for g in compared:
    missed.update(ncbi_set(g, group) - blast_set(g, group))
print()
print("Genomes in which NCBI reports the group and the BLAST screen has no hit for it:")
line = [f"{k} {n}" for k, n in ranked(missed)]
for i in range(0, len(line), 6):
    print("   " + ", ".join(line[i:i + 6]))

print()
print("What NCBI calls the genomes behind each BLAST label (entries of the same group):")
for gs, refs in ordered:
    if set(refs) & intrinsic:
        continue
    k = group(refs[0])
    seen = Counter()
    absent = 0
    for g in gs:
        if g not in ncbi:
            continue
        names = sorted({name for name, tag in ncbi[g] if tag != "POINT" and group(name) == k})
        seen[" + ".join(names) if names else "(no entry of this group)"] += 1
        absent += not names
    print(f"   {', '.join(sorted(refs))}  [{len(gs)} genomes]")
    print("      " + "; ".join(f"{name}: {n}" for name, n in ranked(seen)))

print()
print("aadA and TEM in detail:")
for name in ("aadA1", "aadA2", "aadA22", "blaTEM-1", "blaTEM-135"):
    k = group(name)
    have = {g for g in compared if any(n == name and t != "POINT" for n, t in ncbi[g])}
    hit = {g for g in have if k in blast_set(g, group)}
    alone = {g for g in have - hit
             if {n for n, t in ncbi[g] if group(n) == k and t != "POINT"} == {name}}
    print(f"   NCBI {name:10s} in {len(have):3d} genomes; BLAST has a {k} hit in {len(hit):3d}; "
          f"{len(alone):3d} carry no other {k} entry and get no hit")

print()
neg = [g for g in genomes if not hits[g] - intrinsic]
neg_none = [g for g in neg if g in ncbi and not ncbi_set(g, group)]
neg_some = [g for g in neg if g in ncbi and ncbi_set(g, group)]
neg_blank = [g for g in neg if g not in ncbi]
print(f"Genomes with no BLAST hit outside the chromosomal block: {len(neg)}")
print(f"   NCBI reports no acquired gene either      {len(neg_none)}")
print(f"   NCBI reports at least one                 {len(neg_some)}")
what = Counter()
for g in neg_some:
    what.update(ncbi_set(g, group))
print("      " + ", ".join(f"{k} {n}" for k, n in ranked(what, 8)))
print(f"   the column is empty                       {len(neg_blank)}")
blank = [g for g in genomes if g not in ncbi]
print(f"Genomes with an empty column: {len(blank)}; with no BLAST hit outside the block: "
      f"{len(set(blank) & set(neg))}; with none of mdsA/mdsB/mdsC/golS: "
      f"{len(set(blank) & set(without))}")
print("   their serovar, as given in the export:    "
      + ", ".join(f"{k or '(blank)'} {v}" for k, v in
                  ranked(Counter(meta[g]["Serovar"] for g in blank))))


def serotype(g):
    m = re.search(r"serotype=(.*)$", meta[g]["Computed types"])
    return m.group(1) if m else ""


print()
fos = carriers["FosA7"]
heid = {g for g in genomes if serotype(g) == "Heidelberg"}
print(f"FosA7 by BLAST: {len(fos)} genomes; computed serotype Heidelberg: {len(heid)} genomes; "
      f"both: {len(fos & heid)}")
print("   FosA7 carriers by computed serotype:      "
      + ", ".join(f"{k or '(blank)'} {v}" for k, v in
                  ranked(Counter(serotype(g) for g in fos), 6)))
