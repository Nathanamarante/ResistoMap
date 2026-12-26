#!/usr/bin/env python3
"""Recompute the numbers the README quotes that the notebook itself never prints.

Standard library only (Python 3.8+). Run from anywhere:

    python3 audit/check_readme_numbers.py

Run it on a clean clone. It reads two tables written by ResistoMap.ipynb, under
Data/ResistoMap/NCBI Salmonella Enterica/data_arquivos/:

    5_remoção_duplicatas/remoção_duplicatas.csv   the 716-genome cohort with its NCBI metadata
    6_genes_resistencia/genes_resistência.csv     the BLASTn rows that passed the notebook's filters

plus, in section 3, `data_summary.tsv` and the names of the FASTA files in that folder, and in
section 5 the first MDR table and the notebook itself: its cell counts, two of its lookup
tables, applied again to the cohort, and the list of files its final cell checks. Extra files
placed in the data folder change the file counts of sections 3 and 5.

Section 4 uses the `AMR genotypes` column of the cohort table. That column is not a result of
this project, and no cell of the notebook uses its content (one cell lists it and counts its
missing values). It arrives with the NCBI Pathogen Detection isolate export and holds the
AMRFinderPlus calls that NCBI computes for every assembly it processes
(https://ftp.ncbi.nlm.nih.gov/pathogen/ReadMe.txt). It is used here, after the fact, as an
outside reference for what the notebook's BLAST screen found and what it missed.
AMRFinderPlus itself was never run in this project.

What it cannot recompute, because the files are not in the repository: anything about the
4,783-record isolate export, the 774 assembly files or the 75-sequence query set. The README
quotes those from the notebook's saved outputs.

This script was written in December 2026, after the last change to the notebook's code.
"""
import ast
import csv
import json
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
tem1 = best["TEM-1"].values()
print()
print(f"best identity of the TEM-1 reference alone   {max(tem1):.2f}, "
      f"{sum(i == 100.0 for i in tem1)} genomes at 100%")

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
print(f"   rows {rows[0]}-{rows[-1]} that match no cohort row and no committed FASTA: "
      f"{rows[-1] - rows[0] + 1 - len(rows)}")
rest = summary[rows[-1]:]
cut = min(r["Submission Date"] for r in rest)
late = sorted((summary[i - 1]["Submission Date"], accessions[i - 1]) for i in rows
              if summary[i - 1]["Submission Date"] > cut)
print(f"   assemblies listed after row {rows[-1]}            {len(rest)}, "
      f"submitted from {cut} to {max(r['Submission Date'] for r in rest)}")
print(f"   identifiable assemblies submitted after {cut}: {len(late)} of {len(known)}"
      + "".join(f"; {a} ({d})" for d, a in late))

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
concordance("primary rule with fosA7 left out on both sides",
            lambda x: group(x, ("fosa",)), drop=("fosa7",))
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
with_point = sum(any(t == "POINT" for _, t in ncbi[g]) for g in neg_none)
print(f"      with nothing but the mds genes in the column: {len(neg_none) - with_point}; "
      f"with a point mutation too: {with_point}")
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
print(f"FosA7 by BLAST: {len(fos)} genomes; serotype computed by NCBI is Heidelberg: "
      f"{len(heid)} genomes; both: {len(fos & heid)}")
print("   FosA7 carriers by computed serotype:      "
      + ", ".join(f"{k or '(blank)'} {v}" for k, v in
                  ranked(Counter(serotype(g) for g in fos), 6)))
heid_sub = {g for g in genomes if meta[g]["Serovar"] == "Heidelberg"}
print(f"   by the submitter's `Serovar` column instead: Heidelberg {len(heid_sub)} genomes, "
      f"{len(fos & heid_sub)} of them with FosA7; the column is blank for "
      f"{sum(not meta[g]['Serovar'] for g in genomes)} of {len(genomes)} genomes")
fos_ncbi = {g: {t for n, t in ncbi[g] if group(n, ("fosa",)) == "fosa7"} for g in compared}
fos_ncbi = {g: t for g, t in fos_ncbi.items() if t}
print(f"   NCBI reports fosA7 in {len(fos_ncbi)} genomes "
      f"({sum('COMPLETE' in t for t in fos_ncbi.values())} complete, "
      f"{sum('COMPLETE' not in t for t in fos_ncbi.values())} partial only); "
      f"without a BLAST FosA7 hit: {len(set(fos_ncbi) - fos)}")

print()
print("Misses inside the gene groups that do have a BLAST hit somewhere:")
inside = defaultdict(Counter)
for g in compared:
    b = blast_set(g, group)
    by_group = defaultdict(set)
    for name, tag in ncbi[g]:
        if tag != "POINT" and name not in INTRINSIC_NCBI:
            by_group[group(name)].add(name if tag == "COMPLETE" else f"{name} (partial)")
    for k, names in by_group.items():
        if both[k][1] and k not in b:
            inside[k][" + ".join(sorted(names))] += 1
for k, seen in sorted(inside.items(), key=lambda kv: (-sum(kv[1].values()), kv[0])):
    print(f"   {k:6s} {sum(seen.values()):3d} genomes: "
          + "; ".join(f"{name} {n}" for name, n in ranked(seen)))

# ----------------------------------------------------------------------------- 5
title("5. THE NOTEBOOK'S OWN LOOKUP TABLES, APPLIED AGAIN (README issues 7 to 10 and 13)")
notebook = json.loads((ROOT / "ResistoMap.ipynb").read_text(encoding="utf-8"))
cells = ["".join(c["source"]) for c in notebook["cells"]]
kinds = [c["cell_type"] for c in notebook["cells"]]
print(f"notebook cells                               {len(cells)}, {kinds.count('code')} of them code")
TRIPLE = "'" * 3
open_quotes = [i for i, (src, kind) in enumerate(zip(cells, kinds))
               if kind == "code" and src.count(TRIPLE) % 2]
print(f"code cells with an unclosed {TRIPLE} string         {len(open_quotes)} "
      f"(cell index {', '.join(map(str, open_quotes))}, counted from 0)")


def literal(name):
    """Read a dictionary exactly as the notebook defines it."""
    found = [m for src in cells for m in re.finditer(name + r"\s*=\s*(\{.*?\n\s*\})", src, re.S)]
    if len(found) != 1:
        raise SystemExit(f"expected one definition of {name} in the notebook, found {len(found)}")
    return ast.literal_eval(found[0].group(1))


mdr = read(one("9_*/classificacao_mdr.csv"))
print()
print("first MDR table, genomes by (label, number of classes): "
      + ", ".join(f"({r[0]}, {r[1]}) {n}" for r, n in ranked(Counter(
          (r["MDR"], r["N_Classes_Resistentes"]) for r in mdr))))

sources = literal("tabela_correspondencia_fontes")
original = Counter(r["Fonte_Original"] for r in cohort)
same = sum(sources.get(r["Fonte_Original"], "Outros/Desconhecido") == r["Fonte_Padronizada"]
           for r in cohort)
print()
print(f"isolation-source table                       {len(sources)} entries onto "
      f"{len(set(sources.values()))} categories; exact lookup reproduces the "
      f"committed column in {same} of {len(cohort)} rows")
print(f"   entries that occur in the cohort          {sum(k in original for k in sources)}")
saved = "".join("".join(o.get("text", "")) for c in notebook["cells"] for o in c.get("outputs", []))
listing = saved.split("DISTRIBUIÇÃO POR FONTE DE ISOLAMENTO ===")[1].split("Name: count")[0]
top = [k for k in re.findall(r"^(\S.*?)\s{2,}\d+$", listing, re.M) if k != "NaN"]
print(f"   the notebook's saved output lists the {len(top)} most frequent named sources of the export; "
      f"{sum(k in sources for k in top)} of them are in the table")
placeholders = {k: n for k, n in original.items() if k.lower().startswith("not ")}
print(f"   unclassified strings that are placeholders: {sum(placeholders.values())} genomes ("
      + ", ".join(f"{k} {n}" for k, n in ranked(Counter(placeholders))) + ")")
for k in ("fresh water stream", "dam water"):
    print(f"   `{k}` in the cohort: {original[k]} genomes")

states = literal("dicionario_estados")


def state_of(location):
    """The notebook's `mapear_estado`: first key found anywhere in the lower-cased string."""
    low = location.lower()
    for key, code in states.items():
        if key in low:
            return code, key
    return "Outros", None


# Where the six strings below really are. Checked by hand; everything else the notebook maps
# is mapped to the right state.
REAL_STATE = {
    "Brazil: Curitiba": "PR",
    "Brazil: Fraiburgo, SC": "SC",
    "Brazil: Mato Grosso do Sul": "MS",
    "Brazil: Ribeirao Preto": "SP",
    "Brazil: Rio de Janeiro, Sao Jose do Vale do Rio Preto": "RJ",
    "Brazil:Paraiba": "PB",
}
print()
print(f"state table                                  {len(states)} keys for "
      f"{len(set(states.values()))} states, matched as substrings")
by_state = defaultdict(list)
wrong = unmapped = 0
for r in cohort:
    code, key = state_of(r["Location"])
    by_state[code].append(len(hits[r["BioSample"]]))
    if r["Location"] != "Brazil" and code == "Outros":
        unmapped += 1
    wrong += r["Location"] in REAL_STATE and REAL_STATE[r["Location"]] != code
mapped = len(cohort) - len(by_state["Outros"])
print(f"   records given a state                     {mapped}; with a place named and no state "
      f"found: {unmapped}; given the wrong state: {wrong}")
print("   genomes and mean count per state:         "
      + ", ".join(f"{k} {len(v)} ({statistics.mean(v):.2f})" for k, v in
                  sorted(by_state.items(), key=lambda kv: (-statistics.mean(kv[1]), kv[0]))
                  if k != "Outros"))
print("   wrong assignments:")
for location, n in sorted(loc.items()):
    if location in REAL_STATE:
        code, key = state_of(location)
        print(f"      {n} x {location!r}: counted as {code} through the key {key!r}, "
              f"is in {REAL_STATE[location]}")

checked = [m for src in cells if "entradas_esperadas = [" in src
           for m in re.findall(r'"([^"/]+\.(?:csv|png))"', src)]
present = {p.name for p in DATA.rglob("*") if p.is_file()}
absent = [name for name in checked if name not in present]
print()
print(f"files the notebook's final cell checks       {len(checked)} "
      f"({sum(n.endswith('.csv') for n in checked)} tables, "
      f"{sum(n.endswith('.png') for n in checked)} figures); "
      f"not in this repository: {len(absent)}")
print("   " + ", ".join(absent))
