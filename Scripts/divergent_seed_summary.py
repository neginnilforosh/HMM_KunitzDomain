#!/usr/bin/env python3
"""Summarise the divergent-seed experiment (Scripts/divergent_seed.sh) against the main models.

For every threshold from 1e-1 to 1e-12 and both E-value types, the four models
(10 seeds: structure_based, sequence_based; 11 seeds: structure_11, sequence_11) are
compared on the same sequences (TAP, P17726, is left out of all four). Reported per model:
true positives, false negatives, InterPro-annotated negatives detected ("tick" proteins of
Results/interpro_check.json, without TAP), other false positives, and MCC with the PF00014
labels, with the InterPro-annotated negatives excluded, and with them counted as positives.

Outputs: Results/divergent_seed/summary.json, Results/divergent_seed/threshold_comparison.tsv
Usage:   python3 Scripts/divergent_seed_summary.py
"""
import collections
import csv
import itertools
import json
import math
from pathlib import Path

RES = Path("Results")
DIV = RES / "divergent_seed"
PROC = Path("Data/Processed/divergent_seed")
TAP = "P17726"
MODELS = {"structure_based": RES, "sequence_based": RES, "structure_11": DIV, "sequence_11": DIV}
THRESHOLDS = [10.0 ** -i for i in range(1, 13)]


def load_class(base, model):
    rows = []
    for k in (1, 2):
        for line in open(base / "class" / f"{model}_fold{k}.class"):
            if line.startswith("#"):
                continue
            ident, label, full_e, dom_e = line.rstrip("\n").split("\t")
            acc = ident.split("|")[1]
            if acc != TAP:
                rows.append((ident, acc, int(label), float(full_e), float(dom_e), k))
    return rows


def mcc(tp, fp, fn, tn):
    d = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return (tp * tn - fp * fn) / d if d else 0.0


def counts(rows, ipr, col, thr):
    c = collections.Counter()
    for _, acc, label, full_e, dom_e, _ in rows:
        hit = (full_e if col == "full" else dom_e) <= thr
        kind = "pos" if label == 1 else ("ipr" if acc in ipr else "neg")
        c[(kind, hit)] += 1
    tp, fn = c[("pos", True)], c[("pos", False)]
    ti, ni = c[("ipr", True)], c[("ipr", False)]
    fo, no = c[("neg", True)], c[("neg", False)]
    return {"TP": tp, "FN": fn, "ipr_detected": ti, "ipr_total": ti + ni, "FP_other": fo,
            "MCC_pf00014": round(mcc(tp, fo + ti, fn, no + ni), 4),
            "MCC_ipr_excluded": round(mcc(tp, fo, fn, no), 4),
            "MCC_ipr_positive": round(mcc(tp + ti, fo, fn + ni, no), 4)}


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = ""
        elif name:
            seqs[name] += line
    return seqs


def missing_pairs_per_chain(structural, sequence):
    s, m = read_fasta(structural), read_fasta(sequence)
    cols = {n: [i for i, ch in enumerate(v) if ch not in "-."] for n, v in m.items()}
    names, n_cols = list(s), len(next(iter(s.values())))
    per_chain, total = collections.Counter(), 0
    for c in range(n_cols):
        if all(s[n][c].isupper() for n in names):
            idx = {n: sum(ch not in "-." for ch in s[n][:c]) for n in names}
            for a, b in itertools.combinations(names, 2):
                total += 1
                if cols[a][idx[a]] != cols[b][idx[b]]:
                    per_chain[a] += 1
                    per_chain[b] += 1
    return total, dict(per_chain)


def main():
    ipr = {e["accession"] for e in json.load(open(RES / "interpro_check.json"))["models"]["structure_based"]["entries"]}
    ipr.discard(TAP)
    data = {m: load_class(base, m) for m, base in MODELS.items()}
    assert len({len(v) for v in data.values()}) == 1, "models were evaluated on different sequences"
    table = []
    for col in ("full", "dom"):
        for thr in THRESHOLDS:
            table.append({"evalue": col, "threshold": thr,
                          "models": {m: counts(rows, ipr, col, thr) for m, rows in data.items()}})
    ev = json.load(open(DIV / "evaluation.json"))
    cv = {m: {col: {"threshold_test_fold1": ev[m][col]["cv"]["train2_test1"]["thr"],
                    "threshold_test_fold2": ev[m][col]["cv"]["train1_test2"]["thr"],
                    **{k: ev[m][col]["pooled"][k] for k in ("TP", "FP", "FN", "MCC")}}
               for col in ("full", "dom")} for m in ("structure_11", "sequence_11")}
    total, per_chain = missing_pairs_per_chain(PROC / "seeds11_pdbefold.ali", PROC / "seeds11_muscle5.afa")
    agree = json.load(open(DIV / "alignment_agreement.json"))
    tap_hits = []
    for k in (1, 2):
        for line in open(DIV / f"tap_similarity_fold{k}.tbl"):
            if not line.startswith("#"):
                f = line.split()
                tap_hits.append({"target": f[0], "fold": k, "E": float(f[4]), "bits": float(f[5])})
    watch = ["A0A1Q1NL17", "O62247", "D3GGZ8", "Q8WPG5"] + sorted(ipr)
    evalues = {acc: {m: next((r[3], r[4]) for r in rows if r[1] == acc) for m, rows in data.items()} for acc in watch}
    out = {"excluded_from_evaluation": [TAP], "interpro_negatives": sorted(ipr),
           "alignment": {**agree, "equivalent_pairs_checked": total, "missing_pairs_per_chain": per_chain},
           "tap_similarity_phmmer": tap_hits, "cross_validation": cv,
           "fixed_thresholds": table, "evalues_full_dom": evalues}
    (DIV / "summary.json").write_text(json.dumps(out, indent=1))
    with open(DIV / "threshold_comparison.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        keys = ["TP", "FN", "ipr_detected", "FP_other", "MCC_pf00014", "MCC_ipr_excluded", "MCC_ipr_positive"]
        w.writerow(["evalue", "threshold", "model"] + keys)
        for row in table:
            for m, c in row["models"].items():
                w.writerow([row["evalue"], f"{row['threshold']:.0e}", m] + [c[k] for k in keys])
    print("written:", DIV / "summary.json", DIV / "threshold_comparison.tsv")


if __name__ == "__main__":
    main()
