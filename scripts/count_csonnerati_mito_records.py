#!/usr/bin/env python3
"""
Counts of mitochondrial GenBank records of Cephalopholis sonnerati
(Table 2 and Section 4.3 of the review; records retrieved on 15 December 2026).

Input : data/ncbi_audit_20261215/records_classified.tsv
        (written by scripts/ncbi_audit_cephalopholis.sh)
Output: results/ncbi_audit_counts/csonnerati_mito_records.tsv
        results/ncbi_audit_counts/csonnerati_mito_summary.txt

Run from the repository root:
    python3 scripts/count_csonnerati_mito_records.py [audit_dir] [out_dir]
"""
import collections
import csv
import os
import sys

AUDIT = sys.argv[1] if len(sys.argv) > 1 else "data/ncbi_audit_20261215"
OUT = sys.argv[2] if len(sys.argv) > 2 else "results/ncbi_audit_counts"
os.makedirs(OUT, exist_ok=True)
RED_SEA = {"Saudi Arabia", "Egypt", "Sudan", "Eritrea", "Yemen", "Djibouti", "Israel", "Jordan"}

rows = [r for r in csv.DictReader(open(os.path.join(AUDIT, "records_classified.tsv")), delimiter="\t")
        if r["organism"] == "Cephalopholis sonnerati" and r["mitochondrial"] == "True"]
mitogenomes = [r for r in rows if r["mitogenome_length"] == "True"]
partial = [r for r in rows if r["mitogenome_length"] != "True"]

with open(os.path.join(OUT, "csonnerati_mito_records.tsv"), "w", newline="") as fh:
    keys = ["accession", "length", "mitogenome_length", "markers", "country", "voucher", "isolate", "title"]
    w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(sorted(rows, key=lambda r: r["accession"]))

by_marker = collections.Counter(r["markers"] or "none" for r in partial)
coi = [r for r in partial if r["markers"] == "COI"]
coi_country = collections.Counter(r["country"].split(":")[0].strip() or "not recorded" for r in coi)
L = [f"Mitochondrial records of C. sonnerati: {len(rows)}",
     "Mitogenome-length records: " + ", ".join(r["accession"] for r in mitogenomes),
     f"Partial mitochondrial records: {len(partial)}",
     "  by marker: " + "; ".join(f"{k} {v}" for k, v in by_marker.most_common()),
     f"COI records: {len(coi)}; without a recorded country: {coi_country['not recorded']}",
     "COI records with a Red Sea country: "
     + str(sum(v for k, v in coi_country.items() if k in RED_SEA)),
     "COI records by country: " + "; ".join(f"{k} {v}" for k, v in sorted(coi_country.items()))]
open(os.path.join(OUT, "csonnerati_mito_summary.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
