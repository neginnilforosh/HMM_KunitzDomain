#!/usr/bin/env python3
"""Label check with InterPro: negatives that InterPro annotates as Kunitz.

The negative set contains every Swiss-Prot entry without a PF00014 cross-reference. Some of
these entries carry an InterPro Kunitz annotation (IPR002223 or IPR036880). This script lists
which of them are in the evaluation folds, with their E-values, and recomputes the pooled
cross-validated confusion matrices at the selected thresholds under two alternative labellings:
  relabelled : these entries counted as positives
  excluded   : these entries removed from the evaluation
The HMMs, searches and thresholds are not changed.

Usage: python3 Scripts/interpro_check.py --interpro Data/Raw/uniprot/interpro_kunitz_without_PF00014.tsv \
           --results Results --out Results/interpro_check.json
"""
import argparse
import csv
import json
import math
from pathlib import Path

MODELS = ["structure_based", "sequence_based"]
SCORES = {"full": 2, "dom": 3}


def load_class(results, model):
    rows = {}
    for k in (1, 2):
        for line in open(Path(results) / "class" / f"{model}_fold{k}.class"):
            if line.startswith("#"):
                continue
            ident, label, full, dom = line.rstrip("\n").split("\t")
            rows[ident.split("|")[1]] = {"label": int(label), "full": float(full), "dom": float(dom), "fold": k}
    return rows


def metrics(tp, fp, fn, tn):
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {"TP": tp, "FP": fp, "FN": fn, "TN": tn,
            "MCC": round((tp * tn - fp * fn) / den, 4) if den else 0.0,
            "TPR": round(tp / (tp + fn), 4), "PPV": round(tp / (tp + fp), 4) if tp + fp else 0.0}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--interpro", required=True)
    ap.add_argument("--results", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ipr = {r["Entry"]: r for r in csv.DictReader(open(a.interpro), delimiter="\t")}
    ev = json.load(open(Path(a.results) / "evaluation.json"))
    out = {"interpro_entries": len(ipr), "models": {}}
    for model in MODELS:
        rows = load_class(a.results, model)
        found = sorted(acc for acc in ipr if acc in rows)
        entries = [{"accession": acc, "entry_name": ipr[acc]["Entry Name"], "fold": rows[acc]["fold"],
                    "label": rows[acc]["label"], "full_E": rows[acc]["full"], "best_domain_E": rows[acc]["dom"]}
                   for acc in found]
        res = {"in_evaluation": len(found), "entries": entries}
        for score, _ in SCORES.items():
            cv = ev[model][score]["cv"]
            thr = {2: cv["train1_test2"]["thr"], 1: cv["train2_test1"]["thr"]}
            for mode in ("original", "relabelled", "excluded"):
                tp = fp = fn = tn = 0
                for acc, r in rows.items():
                    label = r["label"]
                    if acc in ipr and mode == "excluded":
                        continue
                    if acc in ipr and mode == "relabelled":
                        label = 1
                    pred = r[score] <= thr[r["fold"]]
                    tp += pred and label == 1
                    fp += pred and label == 0
                    fn += (not pred) and label == 1
                    tn += (not pred) and label == 0
                res[f"{score}_{mode}"] = metrics(tp, fp, fn, tn)
        out["models"][model] = res
    json.dump(out, open(a.out, "w"), indent=1)
    for model, res in out["models"].items():
        print(model, "entries in the folds:", res["in_evaluation"])
        for key in ("full_original", "full_relabelled", "full_excluded", "dom_original", "dom_relabelled", "dom_excluded"):
            print("  ", key, res[key])


if __name__ == "__main__":
    main()
