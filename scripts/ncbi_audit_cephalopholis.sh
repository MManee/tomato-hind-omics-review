#!/usr/bin/env bash
# =============================================================================
# NCBI audit of the genus Cephalopholis (records retrieved on 15 December 2026)
#
# Every nucleotide record of the genus is downloaded and classified from its own
# feature annotation (genes, rRNAs), so that mitogenomes and rRNA genes are found
# regardless of record titles. 16S and 12S rRNA sequences are extracted from every
# record that contains them, including complete mitogenomes. Assemblies, SRA runs
# and BioSamples of the genus are listed as well.
#
# Requirements: Entrez Direct and Python with Biopython.
# Run from the repository root:
#   bash scripts/ncbi_audit_cephalopholis.sh
# Output: data/ncbi_audit_<YYYYMMDD>/  (summary in summary.txt)
# Downstream: scripts/saudi_rrna_distances.py, scripts/count_csonnerati_mito_records.py
# =============================================================================

set -euo pipefail
DATE=$(date +%Y%m%d)
OUT="data/ncbi_audit_${DATE}"
mkdir -p "$OUT"
LOG="$OUT/run_log.txt"
{
  echo "Run started: $(date '+%Y-%m-%d %H:%M:%S %Z')"
  echo "edirect: $(esearch -version 2>/dev/null || echo unknown)"
  echo "python: $(python3 --version 2>&1)"
  python3 -c 'import Bio; print("biopython:", Bio.__version__)'
} > "$LOG"

GENUS='Cephalopholis[Organism]'

# 1. Every nucleotide record of the genus (GenBank, ENA/DDBJ and RefSeq),
#    with the document summary of each record.
echo "Query nuccore: $GENUS" >> "$LOG"
if [ ! -s "$OUT/nuccore_all_summaries.tsv" ]; then
esearch -db nuccore -query "$GENUS" | esummary | \
  xtract -pattern DocumentSummary -def "NA" \
    -element AccessionVersion Organism TaxId CreateDate UpdateDate Slen \
             Biomol Genome SourceDb Completeness Tech BioSample Title \
  > "$OUT/nuccore_all_summaries.tsv"
else
  echo "  (re-using existing summaries)" >> "$LOG"
fi
N=$(wc -l < "$OUT/nuccore_all_summaries.tsv" | tr -d ' ')
echo "  nuccore records: $N" >> "$LOG"

# 2. Full GenBank flat files of every record up to 100 kb (in batches of 200).
#    Longer records are chromosomes and scaffolds of nuclear genome assemblies:
#    they are listed in large_records_skipped.tsv but not downloaded.
#    The step can be resumed: records already in nuccore_all.gb are not fetched again.
MAXLEN=100000
awk -F'\t' -v m=$MAXLEN '$6+0 > m' "$OUT/nuccore_all_summaries.tsv" > "$OUT/large_records_skipped.tsv"
echo "  records longer than $MAXLEN bp (not downloaded): $(wc -l < "$OUT/large_records_skipped.tsv" | tr -d ' ')" >> "$LOG"
rm -f "$OUT"/batch_*
touch "$OUT/nuccore_all.gb"
# remove an incomplete last record left by an interrupted download
awk '{buf = buf $0 "\n"} /^\/\/$/ {printf "%s", buf; buf = ""}' "$OUT/nuccore_all.gb" > "$OUT/tmp.gb"
mv "$OUT/tmp.gb" "$OUT/nuccore_all.gb"
grep '^VERSION' "$OUT/nuccore_all.gb" | awk '{print $2}' | sort -u > "$OUT/have.txt" || true
awk -F'\t' -v m=$MAXLEN '$6+0 <= m {print $1}' "$OUT/nuccore_all_summaries.tsv" | sort -u | \
  comm -23 - "$OUT/have.txt" > "$OUT/todo.txt"
echo "  already downloaded: $(wc -l < "$OUT/have.txt" | tr -d ' '); to download: $(wc -l < "$OUT/todo.txt" | tr -d ' ')" >> "$LOG"
split -l 200 "$OUT/todo.txt" "$OUT/batch_" || true
for b in "$OUT"/batch_*; do
  [ -e "$b" ] || continue
  efetch -db nuccore -id "$(paste -sd, "$b")" -format gb >> "$OUT/nuccore_all.gb"
  rm -f "$b"
  sleep 0.4
done
echo "  GenBank records downloaded: $(grep -c '^LOCUS' "$OUT/nuccore_all.gb")" >> "$LOG"

# 3. Other NCBI databases for the genus
esearch -db assembly -query "$GENUS" | esummary | \
  xtract -pattern DocumentSummary -def "NA" \
    -element AssemblyAccession AssemblyName Organism AssemblyStatus SubmissionDate BioSampleAccn \
  > "$OUT/assemblies.tsv" || true
esearch -db sra -query "$GENUS" | efetch -format runinfo > "$OUT/sra_runinfo.csv" || true
esearch -db biosample -query "$GENUS" | esummary | \
  xtract -pattern DocumentSummary -def "NA" -element Accession Organism Date Title \
  > "$OUT/biosamples.tsv" || true
{
  echo "  assemblies: $(wc -l < "$OUT/assemblies.tsv" | tr -d ' ')"
  echo "  SRA runs: $(( $(wc -l < "$OUT/sra_runinfo.csv" | tr -d ' ') - 1 ))"
  echo "  BioSamples: $(wc -l < "$OUT/biosamples.tsv" | tr -d ' ')"
} >> "$LOG"

# 4. Classify every record from its annotation and extract 16S/12S rRNA
python3 - "$OUT" <<'PY' >> "$LOG"
import sys, os, re, csv, collections
from Bio import SeqIO
from Bio.Align import PairwiseAligner

out = sys.argv[1]
gbfile = os.path.join(out, "nuccore_all.gb")

def norm(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())

MITO_RRNA = {   # checked in this order; short ambiguous keys avoided
    "12S": ["12s", "rnr1", "smallsubunitribosomalrna", "ssurrna", "srrna"],
    "16S": ["16s", "rnr2", "largesubunitribosomalrna", "lsurrna", "lrrna"],
}
GENE_ALIASES = {
    "COI": ["cox1", "coi", "co1", "coxi", "cytochromecoxidasesubuniti", "cytochromeoxidasesubunit1",
            "cytochromecoxidasesubunit1", "cytochromeoxidasesubuniti"],
    "CYTB": ["cytb", "cob", "cytochromeb"],
    "ND2": ["nd2", "nad2", "nadhdehydrogenasesubunit2"],
    "CR": ["dloop", "controlregion"],
}

def rrna_type(feat):
    txt = " ".join(feat.qualifiers.get(k, [""])[0] for k in ("product", "gene", "note"))
    n = norm(txt)
    for name, keys in MITO_RRNA.items():
        if any(k in n for k in keys):
            return name
    return None

def gene_names(rec):
    names = set()
    for f in rec.features:
        if f.type in ("CDS", "gene", "rRNA", "D-loop", "misc_feature", "misc_RNA"):
            for k in ("gene", "product"):
                for v in f.qualifiers.get(k, []):
                    names.add(v.strip())
        if f.type == "D-loop":
            names.add("D-loop")
    return names

def classify(names):
    n = {norm(x) for x in names}
    tags = set()
    for tag, keys in GENE_ALIASES.items():
        if any(any(k == x or x.startswith(k) for k in keys) for x in n):
            tags.add(tag)
    return tags

def src(rec, q):
    for f in rec.features:
        if f.type == "source":
            return f.qualifiers.get(q, [""])[0]
    return ""

rows, s16, s12 = [], [], []
unannotated_mitogenomes = []
seen = set()
for rec in SeqIO.parse(gbfile, "genbank"):
    acc = rec.id
    if acc in seen:
        continue
    seen.add(acc)
    org = rec.annotations.get("organism", "")
    desc = rec.description
    is_mito = (src(rec, "organelle") == "mitochondrion") or "mitochondri" in desc.lower()
    found = {}
    for f in rec.features:
        if f.type == "rRNA":
            t = rrna_type(f)
            if t and t not in found:
                found[t] = str(f.extract(rec.seq))
    # partial rRNA records sometimes carry no rRNA feature: fall back on the title
    if not found and len(rec.seq) < 3000:
        d = norm(desc)
        if "16s" in d or "largesubunitribosomal" in d:
            found["16S"] = str(rec.seq)
        elif "12s" in d or "smallsubunitribosomal" in d:
            found["12S"] = str(rec.seq)
    names = gene_names(rec)
    tags = classify(names) | set(found)
    mitogenome = is_mito and len(rec.seq) >= 15000
    if mitogenome and not found:
        unannotated_mitogenomes.append(acc)
    rows.append(dict(
        accession=acc, organism=org, length=len(rec.seq),
        mitochondrial=is_mito, mitogenome_length=mitogenome,
        markers=";".join(sorted(tags)), unverified=desc.upper().startswith("UNVERIFIED"),
        country=src(rec, "country") or src(rec, "geo_loc_name"),
        voucher=src(rec, "specimen_voucher"), isolate=src(rec, "isolate"),
        date=rec.annotations.get("date", ""), title=desc))
    for t, seq in found.items():
        (s16 if t == "16S" else s12).append((acc, org, seq))

# fallback: locate 16S/12S in unannotated mitogenomes by alignment to an annotated one
if unannotated_mitogenomes:
    ref = {}
    for acc, org, seq in s16:
        if len(seq) > 1500: ref.setdefault("16S", seq)
    for acc, org, seq in s12:
        if len(seq) > 900: ref.setdefault("12S", seq)
    al = PairwiseAligner(); al.mode = "local"
    al.match_score, al.mismatch_score = 2, -3
    al.open_gap_score, al.extend_gap_score = -5, -2
    recs = {r.id: r for r in SeqIO.parse(gbfile, "genbank") if r.id in set(unannotated_mitogenomes)}
    for acc, rec in recs.items():
        g = str(rec.seq).upper()
        for t, rseq in ref.items():
            a = al.align(rseq.upper(), g)[0]
            st, en = a.aligned[1][0][0], a.aligned[1][-1][1]
            (s16 if t == "16S" else s12).append((acc, rec.annotations.get("organism", ""), g[st:en]))
        for r in rows:
            if r["accession"] == acc:
                r["markers"] = ";".join(sorted(set(filter(None, r["markers"].split(";"))) | set(ref)))
                r["note"] = "rRNA located by alignment (no rRNA annotation)"

with open(os.path.join(out, "records_classified.tsv"), "w", newline="") as fh:
    keys = ["accession", "organism", "length", "mitochondrial", "mitogenome_length", "markers",
            "unverified", "country", "voucher", "isolate", "date", "title", "note"]
    w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    for r in rows: w.writerow({k: r.get(k, "") for k in keys})
for name, lst in (("all_16S_rRNA.fasta", s16), ("all_12S_rRNA.fasta", s12)):
    with open(os.path.join(out, name), "w") as fh:
        for acc, org, seq in lst:
            fh.write(f">{acc} {org}\n{seq}\n")

# summary
by_sp = collections.defaultdict(collections.Counter)
for r in rows:
    sp = r["organism"]
    by_sp[sp]["records"] += 1
    if r["mitogenome_length"]: by_sp[sp]["mitogenome"] += 1
    for t in filter(None, r["markers"].split(";")): by_sp[sp][t] += 1
cols = ["records", "mitogenome", "16S", "12S", "COI", "CYTB", "ND2", "CR"]
L = [f"Records classified: {len(rows)}",
     f"16S rRNA sequences extracted: {len(s16)}; 12S rRNA sequences extracted: {len(s12)}",
     f"Mitogenome-length records without rRNA annotation: {len(unannotated_mitogenomes)} "
     f"({', '.join(unannotated_mitogenomes) or 'none'})", "",
     "Species\t" + "\t".join(cols)]
for sp in sorted(by_sp):
    L.append(sp + "\t" + "\t".join(str(by_sp[sp][c]) for c in cols))
focus = [r for r in rows if re.search(r"oligosticta|sonnerati", r["organism"])]
L += ["", "Records of C. oligosticta and C. sonnerati that carry 16S, 12S or are mitogenomes:"]
for r in sorted(focus, key=lambda r: (r["organism"], r["accession"])):
    m = set(r["markers"].split(";"))
    if m & {"16S", "12S"} or r["mitogenome_length"]:
        L.append(f"  {r['accession']}\t{r['organism']}\t{r['length']} bp\t{r['markers']}\t"
                 f"{r['country'] or 'no country'}\t{r['voucher'] or r['isolate'] or ''}\t{r['title'][:80]}")
L += ["", "UNVERIFIED records: " + (", ".join(r["accession"] for r in rows if r["unverified"]) or "none")]
open(os.path.join(out, "summary.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L[:3]))
PY

# 5. Records created on or after the date of the NCBI inventory (1 October 2026)
awk -F'\t' '$4 >= "2026/10/01"' "$OUT/nuccore_all_summaries.tsv" > "$OUT/created_since_20261001.tsv"
{
  echo ""
  echo "Records created on or after 2026/10/01: $(wc -l < "$OUT/created_since_20261001.tsv" | tr -d ' ')"
  cut -f1,2,4,6,13 "$OUT/created_since_20261001.tsv"
  echo ""
  echo "Records longer than 100 kb (nuclear chromosomes/scaffolds; not downloaded): $(wc -l < "$OUT/large_records_skipped.tsv" | tr -d ' ')"
  cut -f1,2,6,13 "$OUT/large_records_skipped.tsv" | head -60
  echo ""
  echo "Assemblies:"; cat "$OUT/assemblies.tsv"
} >> "$OUT/summary.txt"

echo "Finished: $(date '+%Y-%m-%d %H:%M:%S %Z')" >> "$LOG"
echo "Done. Read $OUT/summary.txt"
