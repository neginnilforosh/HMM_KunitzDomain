#!/usr/bin/env python3
"""Write the LaTeX fragments of the report that come straight from the results.

Outputs (Report/generated/):
  model_rows.tex      consistency-test rows of Table 1 (Results/swissprot_scan/summary.json)
  sweep_rows.tex      rows of Table 2 (MCC per fold, full-sequence E-values; selected thresholds bold)
  cv_rows.tex         rows of Table 3 (cross-validated confusion matrices)
  error_rows.tex      rows of Table 4 (misclassified sequences and negatives with E <= 0.1)
  interpro_rows.tex   rows of Table 5 (InterPro label check; one row per E-value type)
  divergent_rows.tex  rows of Table 6 (divergent-seed experiment, Results/divergent_seed/summary.json)
  versions.tex        \\cdhitver, \\blastver from Results/tool_versions_prepare.txt

Usage: python3 Scripts/report_tables.py --processed Data/Processed --results Results --outdir Report/generated
"""
import argparse
import csv
import json
import math
import re
from pathlib import Path

MODELS = ["structure_based", "sequence_based"]


def tex_e(e, none="no hit"):
    """E-value as LaTeX: 4.7e-02 -> $4.7\\times\\Ep{2}$; placeholder 10 -> 'no hit'."""
    if e is None or e >= 10:
        return none
    if e >= 0.1:
        return f"{e:.2g}"
    m, x = f"{e:.1e}".split("e")
    return rf"${m}\times\Ep{{{-int(x)}}}$"


def sweep_rows(ev):
    sel = {(m, k): ev[m]["full"]["cv"][f"train{k}_test{3 - int(k)}"]["thr"] for m in MODELS for k in "12"}
    rows = []
    for i in range(len(ev[MODELS[0]]["full"]["sweep"]["1"])):
        cells = []
        for m in MODELS:
            for k in "12":
                r = ev[m]["full"]["sweep"][k][i]
                v = f"{r['MCC']:.4f}"
                cells.append(rf"\textbf{{{v}}}" if r["thr"] == sel[(m, k)] else v)
        e = round(-math.log10(ev[MODELS[0]]["full"]["sweep"]["1"][i]["thr"]))
        rows.append(rf"$\Ep{{{e}}}$ & " + " & ".join(cells) + r"\\")
    return "\n".join(rows) + "\n\\bottomrule\n"


def cv_rows(ev):
    label = {"structure_based": "Structure-based", "sequence_based": "Sequence-based"}
    rows = []
    for col, name in (("full", "full sequence"), ("dom", "best domain")):
        for m in MODELS:
            cv = ev[m][col]["cv"]
            first = True
            for key, test in (("train2_test1", 1), ("train1_test2", 2)):
                r = cv[key]["test"]
                rows.append(f"{label[m] if first else ''} & {name if first else ''} & {test} & "
                            rf"$\Ep{{{round(-math.log10(cv[key]['thr']))}}}$ & {r['TP']} & {r['FP']} & {r['FN']} & "
                            f"{r['TN']:,} & {r['MCC']:.4f} & {r['TPR']:.4f} / {r['PPV']:.4f}\\\\")
                first = False
            p = ev[m][col]["pooled"]
            rows.append(rf" & & \textit{{pooled}} & & \textbf{{{p['TP']}}} & \textbf{{{p['FP']}}} & \textbf{{{p['FN']}}} & "
                        rf"\textbf{{{p['TN']:,}}} & \textbf{{{p['MCC']:.4f}}} & {p['TPR']:.4f} / {p['PPV']:.4f}\\")
            rows.append(r"\addlinespace" if not (col == "dom" and m == MODELS[-1]) else "")
        if col == "full":
            rows[-1] = r"\midrule"
    return "\n".join(r for r in rows if r) + "\n\\bottomrule\n"


def fasta_info(paths, wanted):
    info, cur = {}, None
    for path in paths:
        for line in open(path):
            if line.startswith(">"):
                acc = line.split("|")[1]
                cur = acc if acc in wanted else None
                if cur:
                    m = re.match(r">\S+ (.*?) OS=(.*?) OX=", line)
                    info[cur] = {"desc": m.group(1), "org": re.sub(r" \(.*", "", m.group(2)), "len": 0}
            elif cur:
                info[cur]["len"] += len(line.strip())
    return info


def load_class(results, model):
    rows = {}
    for k in (1, 2):
        for line in open(Path(results) / "class" / f"{model}_fold{k}.class"):
            if line.startswith("#"):
                continue
            ident, label, full, dom = line.rstrip("\n").split("\t")
            rows[ident.split("|")[1]] = {"label": int(label), "full": float(full), "dom": float(dom), "fold": k}
    return rows


def error_rows(ev, processed, results, interpro):
    S, Q = load_class(results, "structure_based"), load_class(results, "sequence_based")
    ipr = {r["Entry"] for r in csv.DictReader(open(interpro), delimiter="\t")}
    thr = {col: {1: ev["structure_based"][col]["cv"]["train2_test1"]["thr"],
                 2: ev["structure_based"][col]["cv"]["train1_test2"]["thr"]} for col in ("full", "dom")}
    for col in thr:   # both models use the same thresholds (checked)
        assert thr[col] == {1: ev["sequence_based"][col]["cv"]["train2_test1"]["thr"],
                            2: ev["sequence_based"][col]["cv"]["train1_test2"]["thr"]}
    def wrong(r, col):
        return (r[col] <= thr[col][r["fold"]]) != (r["label"] == 1)
    pos = [a for a in S if S[a]["label"] == 1 and any(wrong(R[a], c) for R in (S, Q) for c in ("full", "dom"))]
    neg = [a for a in S if S[a]["label"] == 0 and min(S[a]["full"], Q[a]["full"]) <= 0.1]
    info = fasta_info([Path(processed) / "fold_1.fasta", Path(processed) / "fold_2.fasta"], set(pos) | set(neg))
    rows = []
    for group, accs in (("positive", pos), ("negative", neg)):
        for a in sorted(accs, key=lambda a: (S[a]["full"], a)):
            full_wrong = any(wrong(R[a], "full") for R in (S, Q))
            # positives: * = misclassified only with best-domain E-values;
            # negatives: dagger = false positive at the cross-validated full-sequence threshold
            star = ("$^{*}$" if not full_wrong else "") if group == "positive" else ("$^{\\dagger}$" if full_wrong else "")
            i = info[a]
            rows.append(f"{group} & {a}{star} & {i['desc']} (\\textit{{{i['org']}}}) & {i['len']} & {S[a]['fold']} & "
                        f"{'yes' if a in ipr else '--'} & {tex_e(S[a]['full'])} & {tex_e(Q[a]['full'])}\\\\")
        if group == "positive":
            rows.append(r"\addlinespace")
    return "\n".join(rows) + "\n\\bottomrule\n"


def interpro_rows(ip):
    """One row per E-value type; column groups: the InterPro-annotated negatives kept as negatives,
    excluded, counted as positives (TP, FP, FN, MCC each)."""
    a, b = ip["models"][MODELS[0]], ip["models"][MODELS[1]]
    rows = []
    for score, label in (("full", "full sequence"), ("dom", "best domain")):
        cells = []
        for mode in ("original", "excluded", "relabelled"):
            r = a[f"{score}_{mode}"]
            assert r == b[f"{score}_{mode}"], "the two models differ; Table 5 would need one row per model"
            cells.append(f"{r['TP']} & {r['FP']} & {r['FN']} & {r['MCC']:.4f}")
        rows.append(f"{label} & " + " && ".join(cells) + "\\\\")
    return "\n".join(rows) + "\n\\bottomrule\n"


def model_rows(scan):
    c = {m: scan["consistency"][m] for m in MODELS}
    n = len(c[MODELS[0]]["seeds"])
    return (rf"Training sequences detected & {c[MODELS[0]]['detected_at_threshold']} of {n} & "
            rf"{c[MODELS[1]]['detected_at_threshold']} of {n}\\" "\n"
            rf"Highest E-value (training) & {tex_e(c[MODELS[0]]['max_full_E'])} & {tex_e(c[MODELS[1]]['max_full_E'])}\\" "\n"
            rf"Lowest bit score (training) & {c[MODELS[0]]['min_bits']:.1f} & {c[MODELS[1]]['min_bits']:.1f}\\" "\n"
            "\\bottomrule\n")


def divergent_rows(summary, last=6):
    """Fixed full-sequence thresholds 1e-1 .. 1e-<last>: InterPro-annotated negatives detected,
    true positives, MCC with PF00014 labels and with those negatives excluded."""
    order = ["structure_based", "structure_11", "sequence_11"]
    other = "sequence_based"
    rows = []
    for r in summary["fixed_thresholds"]:
        e = round(-math.log10(r["threshold"]))
        if r["evalue"] != "full" or e > last:
            continue
        m = r["models"]
        # the ten-seed sequence-based model may differ only where the caption says so
        for key in ("TP", "MCC_ipr_excluded"):
            assert m[other][key] == m["structure_based"][key], (e, key)
        groups = [[str(m[k]["ipr_detected"]) for k in order], [str(m[k]["TP"]) for k in order],
                  [f"{m[k]['MCC_pf00014']:.4f}" for k in order], [f"{m[k]['MCC_ipr_excluded']:.4f}" for k in order]]
        rows.append(rf"$\Ep{{{e}}}$ & " + " && ".join(" & ".join(g) for g in groups) + r"\\")
    return "\n".join(rows) + "\n\\bottomrule\n"


def versions(path):
    txt = Path(path).read_text() if Path(path).exists() else ""
    def grab(pattern, default):
        m = re.search(pattern, txt)
        return m.group(1) if m else default
    cdhit = grab(r"CD-HIT version ([0-9.]+)", "??")
    blast = grab(r"blastp: +([0-9.]+)", "??")
    return f"\\newcommand{{\\cdhitver}}{{{cdhit}}}\n\\newcommand{{\\blastver}}{{{blast}}}\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--processed", default="Data/Processed")
    ap.add_argument("--results", default="Results")
    ap.add_argument("--interpro", default="Data/Raw/uniprot/interpro_kunitz_without_PF00014.tsv")
    ap.add_argument("--outdir", default="Report/generated")
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    R = Path(a.results)
    ev = json.load(open(R / "evaluation.json"))
    ip = json.load(open(R / "interpro_check.json"))
    scan = json.load(open(R / "swissprot_scan" / "summary.json"))
    (out / "model_rows.tex").write_text(model_rows(scan))
    (out / "sweep_rows.tex").write_text(sweep_rows(ev))
    (out / "cv_rows.tex").write_text(cv_rows(ev))
    (out / "error_rows.tex").write_text(error_rows(ev, a.processed, a.results, a.interpro))
    (out / "interpro_rows.tex").write_text(interpro_rows(ip))
    (out / "versions.tex").write_text(versions(R / "tool_versions_prepare.txt"))
    div = R / "divergent_seed" / "summary.json"
    if div.exists():
        (out / "divergent_rows.tex").write_text(divergent_rows(json.load(open(div))))
    print("written:", ", ".join(p.name for p in sorted(out.iterdir())))


if __name__ == "__main__":
    main()
