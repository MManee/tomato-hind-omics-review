#!/usr/bin/env python3
"""
Distances between the 16S and 12S rRNA records deposited in GenBank as
Cephalopholis sonnerati from Saudi Arabia and all other Cephalopholis records
(Table 1 and Section 2.3 of the review).

Input  (written by scripts/ncbi_audit_cephalopholis.sh):
    data/ncbi_audit_20261215/all_16S_rRNA.fasta
    data/ncbi_audit_20261215/all_12S_rRNA.fasta
    data/ncbi_audit_20261215/records_classified.tsv
Output: results/saudi_rrna_distances/

Method
  * The terminal regions of several reads of the 2016 Saudi Arabian submission
    contain clusters of differences from all independent Cephalopholis sequences
    (low-quality read ends). Comparisons are therefore restricted to internal
    windows of the query reads bounded by conserved motifs:
      16S rRNA: from CAATCACTTGTC to CGATTAAAG  (positions 67-551 of KX298697)
      12S rRNA: from GGGAACAAGGAG to GAGGAGCCTGTTCT (positions 54-524 of KX298707)
  * Each reference sequence is aligned to the query window by pairwise global
    alignment without end-gap penalties (Biopython PairwiseAligner; match 2,
    mismatch -3, gap open -5, gap extension -2), in both orientations; the
    orientation with the higher score is kept.
  * Uncorrected p-distance = differences / compared positions, where compared
    positions are aligned positions with an unambiguous base (A, C, G, T) in
    both sequences; alignment gaps are excluded. Internal gap openings are
    counted separately.
  * All records of the submitting study (KX298682-KX298714) are excluded from
    the reference set; RefSeq copies (NC_ accessions) are listed but not used in
    the summary.

Run from the repository root:
    python3 scripts/saudi_rrna_distances.py [audit_dir] [out_dir]
"""
import csv
import datetime
import itertools
import os
import platform
import re
import sys

import Bio
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

AUDIT = sys.argv[1] if len(sys.argv) > 1 else "data/ncbi_audit_20261215"
OUT = sys.argv[2] if len(sys.argv) > 2 else "results/saudi_rrna_distances"
os.makedirs(OUT, exist_ok=True)

QUERIES = {
    "16S": ["KX298697.1", "KX298698.1", "KX298699.1"],
    "12S": ["KX298707.1", "KX298708.1", "KX298709.1", "KX298710.1"],
}
WINDOW_MOTIFS = {
    "16S": ("CAATCACTTGTC", "CGATTAAAG"),
    "12S": ("GGGAACAAGGAG", "GAGGAGCCTGTTCT"),
}
FOCAL = {"Cephalopholis sonnerati", "Cephalopholis oligosticta"}
MITOGENOME_REF = "KC593378.1"          # C. sonnerati mitogenome used as reference
MIN_COVER_16S = 0.99                    # fraction of the window compared (16S summary)
MIN_COMPARED_12S = 400                  # compared positions (12S summary)
ABERRANT_P = 5.0                        # % divergence from KC593378 (16S)
ABERRANT_GAPS = 5                       # internal gap openings relative to the query window

ACGT = set("ACGT")
al = PairwiseAligner()
al.mode = "global"
al.match_score, al.mismatch_score = 2, -3
al.open_gap_score, al.extend_gap_score = -5, -2
al.end_insertion_score = al.end_deletion_score = 0   # no end-gap penalties


def submission(acc):
    m = re.match(r"KX298(\d{3})\.\d+$", acc)
    return bool(m) and 682 <= int(m.group(1)) <= 714


def load_fasta(path):
    recs = {}
    for r in SeqIO.parse(path, "fasta"):
        org = r.description.split(" ", 1)[1] if " " in r.description else ""
        recs[r.id] = (org, str(r.seq).upper())
    return recs


def window(seq, locus):
    a, b = WINDOW_MOTIFS[locus]
    st = seq.index(a)
    en = seq.index(b, st) + len(b)
    return st, en


def align(win, ref):
    best = None
    for s in (ref, str(Seq(ref).reverse_complement())):
        a = al.align(win, s)[0]
        if best is None or a.score > best[0].score:
            best = (a, s)
    return best


def compare(win, ref):
    a, s = align(win, ref)
    blocks_w, blocks_r = a.aligned
    comp = 0
    diffs = []
    states = {}
    for (ws, we), (rs, _) in zip(blocks_w, blocks_r):
        for i in range(we - ws):
            x, y = win[ws + i], s[rs + i]
            states[ws + i + 1] = y
            if x in ACGT and y in ACGT:
                comp += 1
                if x != y:
                    diffs.append(ws + i + 1)
    gaps = sum(1 for k in range(1, len(blocks_w))
               if blocks_w[k][0] != blocks_w[k - 1][1] or blocks_r[k][0] != blocks_r[k - 1][1])
    return comp, diffs, gaps, states


def pdist(d, c):
    return round(100 * d / c, 2) if c else None


meta = {r["accession"]: r for r in csv.DictReader(
    open(os.path.join(AUDIT, "records_classified.tsv")), delimiter="\t")}
seqs = {"16S": load_fasta(os.path.join(AUDIT, "all_16S_rRNA.fasta")),
        "12S": load_fasta(os.path.join(AUDIT, "all_12S_rRNA.fasta"))}

log = [f"Run: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
       f"Python {platform.python_version()}; Biopython {Bio.__version__}",
       f"Input: {AUDIT}", ""]
summary = []

for locus in ("16S", "12S"):
    recs = seqs[locus]
    q0 = QUERIES[locus][0]
    st, en = window(recs[q0][1], locus)
    W = recs[q0][1][st:en]
    summary.append(f"== {locus} rRNA: window = positions {st + 1}-{en} of {q0} ({len(W)} bp)")

    # queries identical to one another within their own windows?
    qwins = {}
    for q in QUERIES[locus]:
        s = recs[q][1]
        a, b = window(s, locus)
        qwins[q] = s[a:b]
    summary.append("Query windows identical: " + str(len(set(qwins.values())) == 1))

    rows = []
    for acc, (org, s) in recs.items():
        if acc in QUERIES[locus]:
            continue
        c, d, g, _ = compare(W, s)
        m = meta.get(acc, {})
        rows.append(dict(reference=acc, species=org, country=m.get("country", ""),
                         voucher_or_isolate=m.get("voucher", "") or m.get("isolate", ""),
                         same_submission=submission(acc), refseq=acc.startswith("NC_"),
                         compared=c, coverage=round(c / len(W), 3), differences=len(d),
                         p_distance=pdist(len(d), c), internal_gap_openings=g,
                         difference_positions=",".join(map(str, d))))
    rows.sort(key=lambda r: (r["p_distance"] if r["p_distance"] is not None else 999, r["reference"]))
    with open(os.path.join(OUT, f"distances_{locus}.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    indep = [r for r in rows if not r["same_submission"] and not r["refseq"]]
    if locus == "16S":
        kc = recs[MITOGENOME_REF][1]
        aberrant = {}
        for r in indep:
            if r["species"] != "Cephalopholis sonnerati":
                continue
            _, _, _, sr = compare(W, recs[r["reference"]][1])
            _, _, _, sk = compare(W, kc)
            cp = [k for k in sr if k in sk and sr[k] in ACGT and sk[k] in ACGT]
            if len(cp) < 0.5 * len(W):          # too little overlap to judge; reported below
                continue
            dv = pdist(sum(sr[k] != sk[k] for k in cp), len(cp))
            if dv > ABERRANT_P:
                aberrant[r["reference"]] = f"{dv}% from {MITOGENOME_REF}"
            elif r["internal_gap_openings"] > ABERRANT_GAPS:
                aberrant[r["reference"]] = (f"{r['internal_gap_openings']} internal gap openings "
                                            f"relative to the query window")
        core = [r for r in indep if r["species"] == "Cephalopholis sonnerati"
                and r["coverage"] >= MIN_COVER_16S and r["reference"] not in aberrant]
        olig = [r for r in indep if r["species"] == "Cephalopholis oligosticta"]
        summary.append("C. oligosticta (independent): " + "; ".join(
            f"{r['reference']} {r['p_distance']}% ({r['differences']}/{r['compared']})" for r in olig))
        summary.append(f"C. sonnerati references (coverage >= {MIN_COVER_16S}, not aberrant): n = {len(core)}")
        for r in core:
            summary.append(f"  {r['reference']}\t{r['p_distance']}%\t({r['differences']}/{r['compared']})\t"
                           f"positions {r['difference_positions']}")
        summary.append(f"  range {min(r['p_distance'] for r in core)}-{max(r['p_distance'] for r in core)}%")
        summary.append("C. sonnerati records not used as references:")
        for acc, why in aberrant.items():
            summary.append(f"  {acc}: {why}")
        short = [r for r in indep if r["species"] == "Cephalopholis sonnerati"
                 and r["coverage"] < MIN_COVER_16S and r["reference"] not in aberrant]
        for r in short:
            summary.append(f"  {r['reference']}: compared over {r['compared']} positions only")

        # positions where the independent C. oligosticta reference differs from every core reference
        olig_states = compare(W, recs[olig[0]["reference"]][1])[3]
        core_states = {r["reference"]: compare(W, recs[r["reference"]][1])[3] for r in core}
        diag = [p for p in range(1, len(W) + 1)
                if olig_states.get(p) in ACGT
                and all(cs.get(p) in ACGT and cs.get(p) != olig_states[p] for cs in core_states.values())]
        summary.append("Window positions where " + olig[0]["reference"] + " differs from all core C. sonnerati "
                       "references: " + ", ".join(f"{p} (= {q0} position {st + p}; query {W[p - 1]}, "
                                                  f"{olig[0]['reference']} {olig_states[p]}, C. sonnerati "
                                                  f"{'/'.join(sorted({cs[p] for cs in core_states.values()}))})"
                                                  for p in diag))
        # states at these positions in every Cephalopholis 16S record
        with open(os.path.join(OUT, "diagnostic_positions_16S.tsv"), "w") as fh:
            fh.write("accession\tspecies\t" + "\t".join(f"pos_{st + p}" for p in diag) + "\n")
            combos = {}
            for acc, (org, s) in recs.items():
                stt = compare(W, s)[3]
                vals = [stt.get(p, "-") for p in diag]
                fh.write(f"{acc}\t{org}\t" + "\t".join(vals) + "\n")
                if all(v in ACGT for v in vals) and not submission(acc):
                    combos.setdefault("".join(vals), set()).add(org)
        qcombo = "".join(W[p - 1] for p in diag)
        summary.append(f"Species with the query combination {qcombo} at these positions (records with data "
                       f"at all positions, excluding the submitting study): {', '.join(sorted(combos.get(qcombo, [])))}")

        # divergence among the core C. sonnerati references and KM656818
        names = [r["reference"] for r in core] + [olig[0]["reference"]]
        st_all = dict(core_states)
        st_all[olig[0]["reference"]] = olig_states
        pw = []
        for a, b in itertools.combinations(names, 2):
            cp = [k for k in st_all[a] if k in st_all[b] and st_all[a][k] in ACGT and st_all[b][k] in ACGT]
            d = sum(st_all[a][k] != st_all[b][k] for k in cp)
            pw.append((a, b, len(cp), d, pdist(d, len(cp))))
        with open(os.path.join(OUT, "pairwise_16S_references.tsv"), "w") as fh:
            fh.write("reference_1\treference_2\tcompared\tdifferences\tp_distance\n")
            for row in pw:
                fh.write("\t".join(map(str, row)) + "\n")
        within = [x for x in pw if olig[0]["reference"] not in x[:2]]
        mx = max(within, key=lambda x: x[4])
        summary.append(f"Maximum divergence among core C. sonnerati references: {mx[4]}% ({mx[0]} vs {mx[1]}, "
                       f"{mx[3]}/{mx[2]})")
    else:
        full = [r for r in indep if r["compared"] >= MIN_COMPARED_12S]
        summary.append(f"References compared over >= {MIN_COMPARED_12S} positions (nearest first):")
        for r in full[:8]:
            summary.append(f"  {r['reference']}\t{r['species']}\t{r['p_distance']}%\t"
                           f"({r['differences']}/{r['compared']})\tpositions {r['difference_positions']}")
        olig = [r for r in indep if r["species"] == "Cephalopholis oligosticta"]
        summary.append("Independent C. oligosticta 12S records (overlap with the window): " + "; ".join(
            f"{r['reference']} {r['compared']} positions, {r['differences']} differences" for r in olig))
        same = [r for r in rows if r["same_submission"] and r["species"] == "Cephalopholis oligosticta"]
        summary.append("Same-submission C. oligosticta records (not used as evidence): " + "; ".join(
            f"{r['reference']} {r['p_distance']}%" for r in same))
        # states at the positions that separate the queries from the C. sonnerati mitogenome
        kc = next(r for r in rows if r["reference"] == MITOGENOME_REF)
        pos = [int(p) for p in kc["difference_positions"].split(",") if p]
        with open(os.path.join(OUT, "positions_12S_vs_mitogenome.tsv"), "w") as fh:
            fh.write("accession\tspecies\t" + "\t".join(f"pos_{st + p}" for p in pos) + "\n")
            fh.write(f"{q0}\tquery\t" + "\t".join(W[p - 1] for p in pos) + "\n")
            for acc, (org, s) in recs.items():
                stt = compare(W, s)[3]
                vals = [stt.get(p, "-") for p in pos]
                if any(v != "-" for v in vals):
                    fh.write(f"{acc}\t{org}\t" + "\t".join(vals) + "\n")
        summary.append(f"Window positions separating the queries from {MITOGENOME_REF}: " + ", ".join(
            f"{p} (= {q0} position {st + p})" for p in pos))
    summary.append("")

open(os.path.join(OUT, "summary.txt"), "w").write("\n".join(log + summary) + "\n")
print("\n".join(log + summary))
