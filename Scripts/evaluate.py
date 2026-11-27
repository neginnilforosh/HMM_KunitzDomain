#!/usr/bin/env python3
"""Build .class files from hmmsearch --tblout output and evaluate both HMMs.

Labels: 1 = Kunitz positive (pos_k.fasta), 0 = negative (neg_k.fasta).
Sequences not reported by hmmsearch (-E 10) receive the placeholder E-value 10.
Two E-value types are evaluated: full-sequence (tblout col 5) and best 1-domain
(tblout col 8).

Threshold selection follows a 2-fold cross-validation: the threshold that
maximises MCC on one fold (ties -> the most stringent threshold) is applied to
the other fold, and vice versa. Pooled test performance is the sum of the two
test confusion matrices.

Usage: python3 Scripts/evaluate.py --processed Data/Processed --results Results \
           --models structure_based sequence_based
Inputs:  <processed>/pos_k.fasta, <processed>/fold_k.fasta, <results>/hmmsearch/<model>_foldk.tbl
Outputs: <results>/class/<model>_foldk.class, <results>/evaluation.json, <results>/threshold_sweep.tsv
"""
import argparse
import json
import math
from pathlib import Path

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--processed", default="Data/Processed")
ap.add_argument("--results", default="Results")
ap.add_argument("--models", nargs="+", default=["structure_based", "sequence_based"])
ARGS = ap.parse_args()
PROC = Path(ARGS.processed)
RES = Path(ARGS.results)
(RES / "class").mkdir(parents=True, exist_ok=True)
POS = {1: PROC / "pos_1.fasta", 2: PROC / "pos_2.fasta"}
MODELS = ARGS.models
THRESHOLDS = [10.0 ** -i for i in range(1, 13)]
PLACEHOLDER = 10.0


def fasta_ids(path):
    with open(path) as fh:
        return [line[1:].split()[0] for line in fh if line.startswith(">")]


def read_tbl(path):
    hits = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.split()
            hits[c[0]] = (float(c[4]), float(c[5]), float(c[7]))
    return hits


def fold_ids(k):
    pos = fasta_ids(POS[k])
    allids = fasta_ids(PROC / f"fold_{k}.fasta")
    pos_set = set(pos)
    neg = [i for i in allids if i not in pos_set]
    return pos, neg


def confusion(rows, thr, col):
    tp = fp = tn = fn = 0
    for _, label, full, dom in rows:
        e = full if col == "full" else dom
        pred = e <= thr
        if label == 1:
            tp += pred
            fn += not pred
        else:
            fp += pred
            tn += not pred
    return {"TP": tp, "FP": fp, "TN": tn, "FN": fn}


def metrics(cm):
    tp, fp, tn, fn = cm["TP"], cm["FP"], cm["TN"], cm["FN"]
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {
        **cm,
        "MCC": (tp * tn - fp * fn) / den if den else 0.0,
        "TPR": tp / (tp + fn) if tp + fn else 0.0,
        "PPV": tp / (tp + fp) if tp + fp else 0.0,
        "FPR": fp / (fp + tn) if fp + tn else 0.0,
        "ACC": (tp + tn) / (tp + tn + fp + fn),
    }


def best_threshold(sweep):
    # max MCC; ties -> most stringent (smallest) threshold
    best = max(r["MCC"] for r in sweep)
    cands = [r for r in sweep if abs(r["MCC"] - best) < 1e-12]
    return min(cands, key=lambda r: r["thr"])


def main():
    out = {}
    folds = {k: fold_ids(k) for k in (1, 2)}
    for model in MODELS:
        out[model] = {"folds": {}}
        rows_by_fold = {}
        for k in (1, 2):
            hits = read_tbl(RES / "hmmsearch" / f"{model}_fold{k}.tbl")
            pos, neg = folds[k]
            rows = []
            for i in pos:
                h = hits.get(i)
                rows.append((i, 1, h[0] if h else PLACEHOLDER, h[2] if h else PLACEHOLDER))
            for i in neg:
                h = hits.get(i)
                rows.append((i, 0, h[0] if h else PLACEHOLDER, h[2] if h else PLACEHOLDER))
            rows_by_fold[k] = rows
            with open(RES / "class" / f"{model}_fold{k}.class", "w") as fh:
                fh.write("#id\tlabel\tfullseq_E\tbestdomain_E\n")
                for r in rows:
                    fh.write(f"{r[0]}\t{r[1]}\t{r[2]:.3g}\t{r[3]:.3g}\n")
            out[model]["folds"][k] = {
                "n_pos": len(pos), "n_neg": len(neg),
                "neg_with_hit": sum(1 for r in rows if r[1] == 0 and r[2] < PLACEHOLDER),
                "pos_without_hit": sum(1 for r in rows if r[1] == 1 and r[2] >= PLACEHOLDER),
            }
        for col in ("full", "dom"):
            sweeps = {}
            for k in (1, 2):
                sweeps[k] = [dict(thr=t, **metrics(confusion(rows_by_fold[k], t, col))) for t in THRESHOLDS]
            cv = {}
            for train, test in ((1, 2), (2, 1)):
                sel = best_threshold(sweeps[train])
                test_row = next(r for r in sweeps[test] if r["thr"] == sel["thr"])
                cv[f"train{train}_test{test}"] = {"thr": sel["thr"], "train_MCC": sel["MCC"], "test": test_row}
            pooled = {key: cv["train1_test2"]["test"][key] + cv["train2_test1"]["test"][key] for key in ("TP", "FP", "TN", "FN")}
            out[model][col] = {"sweep": sweeps, "cv": cv, "pooled": metrics(pooled)}
        # E-value statistics on pooled folds (full-sequence)
        allrows = rows_by_fold[1] + rows_by_fold[2]
        pos_e = sorted(r[2] for r in allrows if r[1] == 1)
        neg_e = sorted(r[2] for r in allrows if r[1] == 0)
        pos_d = sorted(r[3] for r in allrows if r[1] == 1)
        out[model]["stats"] = {
            "pos_min_full": pos_e[0], "pos_max_full": pos_e[-1], "pos_median_full": pos_e[len(pos_e) // 2],
            "pos_min_dom": pos_d[0], "pos_max_dom": pos_d[-1],
            "neg_min_full": neg_e[0],
            "neg_hits": sum(1 for e in neg_e if e < PLACEHOLDER),
            "neg_le_1e-3": sum(1 for e in neg_e if e <= 1e-3),
            "neg_le_1e-5": sum(1 for e in neg_e if e <= 1e-5),
            "pos_gt_1e-5": sum(1 for e in pos_e if e > 1e-5),
            "best_pos": min((r for r in allrows if r[1] == 1), key=lambda r: r[2])[0],
            "worst_pos": max((r for r in allrows if r[1] == 1), key=lambda r: r[2])[0],
            "best_neg": min((r for r in allrows if r[1] == 0), key=lambda r: r[2])[0],
        }
    with open(RES / "evaluation.json", "w") as fh:
        json.dump(out, fh, indent=1)
    # human-readable sweep
    with open(RES / "threshold_sweep.tsv", "w") as fh:
        fh.write("model\tevalue_type\tfold\tthreshold\tTP\tFP\tTN\tFN\tMCC\tTPR\tPPV\tFPR\n")
        for model in MODELS:
            for col in ("full", "dom"):
                for k in (1, 2):
                    for r in out[model][col]["sweep"][k]:
                        fh.write(f"{model}\t{col}\t{k}\t{r['thr']:.0e}\t{r['TP']}\t{r['FP']}\t{r['TN']}\t{r['FN']}\t{r['MCC']:.4f}\t{r['TPR']:.4f}\t{r['PPV']:.4f}\t{r['FPR']:.2e}\n")
    print(json.dumps({m: {c: {"cv": {kk: {"thr": v["thr"], "train_MCC": round(v["train_MCC"], 4), "test": {x: (round(v["test"][x], 4) if isinstance(v["test"][x], float) else v["test"][x]) for x in ("TP", "FP", "TN", "FN", "MCC", "TPR", "PPV")}} for kk, v in out[m][c]["cv"].items()}, "pooled": {x: (round(out[m][c]["pooled"][x], 4) if isinstance(out[m][c]["pooled"][x], float) else out[m][c]["pooled"][x]) for x in ("TP", "FP", "TN", "FN", "MCC", "TPR", "PPV")}} for c in ("full", "dom")} | {"stats": out[m]["stats"], "folds": out[m]["folds"]} for m in MODELS}, indent=1))


if __name__ == "__main__":
    main()
