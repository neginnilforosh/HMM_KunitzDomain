#!/usr/bin/env python3
"""Write the LaTeX fragments of the report that come straight from the results.

Outputs (Report/generated/):
  sweep_rows.tex     rows of Table 2 and its closing rule (MCC per fold, full-sequence E-values; selected thresholds bold)
  interpro_rows.tex  rows of Table 5 (InterPro label check; one row per E-value type)
  divergent_rows.tex rows of Table 6 (divergent-seed experiment, Results/divergent_seed/summary.json)
  versions.tex       \\cdhitver, \\blastver from Results/tool_versions_prepare.txt

Usage: python3 Scripts/report_tables.py --results Results --outdir Report/generated
"""
import argparse
import json
import math
import re
from pathlib import Path

MODELS = ["structure_based", "sequence_based"]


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


def interpro_rows(ip):
    """One row per E-value type; column groups: the 12 entries kept as negatives, excluded,
    counted as positives (TP, FP, FN, MCC each)."""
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
    blast = grab(r"blastp: ([0-9.]+)", "??")
    return f"\\newcommand{{\\cdhitver}}{{{cdhit}}}\n\\newcommand{{\\blastver}}{{{blast}}}\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", default="Results")
    ap.add_argument("--outdir", default="Report/generated")
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    ev = json.load(open(Path(a.results) / "evaluation.json"))
    ip = json.load(open(Path(a.results) / "interpro_check.json"))
    (out / "sweep_rows.tex").write_text(sweep_rows(ev))
    (out / "interpro_rows.tex").write_text(interpro_rows(ip))
    (out / "versions.tex").write_text(versions(Path(a.results) / "tool_versions_prepare.txt"))
    div = Path(a.results) / "divergent_seed" / "summary.json"
    if div.exists():
        (out / "divergent_rows.tex").write_text(divergent_rows(json.load(open(div))))
    print("written:", ", ".join(p.name for p in sorted(out.iterdir())))


if __name__ == "__main__":
    main()
