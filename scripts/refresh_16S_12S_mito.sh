#!/usr/bin/env bash
# Re-check NCBI for Cephalopholis 16S rRNA, 12S rRNA and mitogenome records
# and compare them with the snapshot used in the manuscript
# (data/ncbi_inventory_20261001/verify_saudi/).
#
# Run from the repository root (Entrez Direct and Biopython needed):
#   cd ~/Documents/tomato-hind-omics-review
#   bash scripts/refresh_16S_12S_mito.sh
#
# Output: data/refresh_<YYYYMMDD>/  (summary.txt is the file to read first)

set -euo pipefail
DATE=$(date +%Y%m%d)
OUT="data/refresh_${DATE}"
OLD="data/ncbi_inventory_20261001/verify_saudi"
mkdir -p "$OUT"
LOG="$OUT/run_log.txt"
{
  echo "Run started: $(date '+%Y-%m-%d %H:%M:%S %Z')"
  echo "edirect: $(esearch -version 2>/dev/null || echo unknown)"
  echo "python: $(python3 --version 2>&1)"
} > "$LOG"

FIELDS='-element AccessionVersion Organism CreateDate UpdateDate Slen Title'
summ () {   # $1 query, $2 output tsv
  echo "Query: $1" >> "$LOG"
  esearch -db nuccore -query "$1" | esummary | \
    xtract -pattern DocumentSummary $FIELDS > "$2"
  echo "  records: $(wc -l < "$2" | tr -d ' ')" >> "$LOG"
}

# 1. 16S and 12S rRNA records of the genus (RefSeq copies excluded)
Q16='Cephalopholis[Organism] AND mitochondrion[Filter] AND ("16S"[Title] OR "l-rRNA"[Title] OR "large subunit ribosomal RNA"[Title]) NOT srcdb_refseq[PROP]'
Q12='Cephalopholis[Organism] AND mitochondrion[Filter] AND ("12S"[Title] OR "s-rRNA"[Title] OR "small subunit ribosomal RNA"[Title]) NOT srcdb_refseq[PROP]'
summ "$Q16" "$OUT/16S_records.tsv"
summ "$Q12" "$OUT/12S_records.tsv"

# 2. Complete mitochondrial genomes of the genus
QMT='Cephalopholis[Organism] AND mitochondrion[Filter] AND "complete genome"[Title]'
summ "$QMT" "$OUT/mitogenomes.tsv"

# 3. Every nuccore record of C. oligosticta (any gene)
summ '"Cephalopholis oligosticta"[Organism]' "$OUT/oligosticta_all.tsv"

# 4. Every Cephalopholis record with Saudi Arabia, Red Sea or Gulf of Aden in the record
summ 'Cephalopholis[Organism] AND ("Saudi Arabia"[All Fields] OR "Red Sea"[All Fields] OR "Gulf of Aden"[All Fields])' "$OUT/red_sea_records.tsv"

# 5. Full GenBank records of the 16S, 12S and mitogenome sets (for rebuilding the tree)
for set in 16S 12S; do
  cut -f1 "$OUT/${set}_records.tsv" | efetch -db nuccore -format gb > "$OUT/${set}_records.gb"
done
cut -f1 "$OUT/mitogenomes.tsv" | efetch -db nuccore -format gb > "$OUT/mitogenomes.gb"

# 6. Compare with the October 2026 snapshot
python3 - "$OUT" "$OLD" <<'PY' >> "$LOG"
import sys, re, glob, os
out, old = sys.argv[1], sys.argv[2]
old_acc = set()
for f in glob.glob(os.path.join(old, "*.gb")):
    for line in open(f):
        if line.startswith("VERSION"):
            old_acc.add(line.split()[1])
def read(name):
    rows = []
    for line in open(os.path.join(out, name)):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 6:
            rows.append(dict(acc=p[0], org=p[1], created=p[2], updated=p[3], length=p[4], title=p[5]))
    return rows
def created_after(r, cutoff="2026/10/01"):
    return r["created"] >= cutoff
lines = []
for name, label in [("16S_records.tsv", "16S rRNA"), ("12S_records.tsv", "12S rRNA"),
                    ("mitogenomes.tsv", "complete mitogenomes"),
                    ("oligosticta_all.tsv", "C. oligosticta, all records"),
                    ("red_sea_records.tsv", "Saudi Arabia / Red Sea / Gulf of Aden")]:
    rows = read(name)
    new_any = [r for r in rows if r["acc"] not in old_acc]
    new_recent = [r for r in rows if created_after(r)]
    lines.append(f"\n== {label}: {len(rows)} records now")
    lines.append(f"   not in the October snapshot: {len(new_any)}")
    lines.append(f"   created on or after 2026/10/01: {len(new_recent)}")
    for r in new_recent:
        lines.append(f"     {r['acc']}  {r['org']}  created {r['created']}  {r['length']} bp  {r['title'][:90]}")
    if name in ("oligosticta_all.tsv", "mitogenomes.tsv"):
        species = sorted(set(r["org"] for r in rows))
        lines.append("   species: " + "; ".join(species))
        if name == "mitogenomes.tsv":
            lines.append("   C. oligosticta mitogenome present: " +
                         ("YES" if any("oligosticta" in r["org"] for r in rows) else "no"))
open(os.path.join(out, "summary.txt"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
PY

echo "Finished: $(date '+%Y-%m-%d %H:%M:%S %Z')" >> "$LOG"
echo "Done. Read $OUT/summary.txt"
