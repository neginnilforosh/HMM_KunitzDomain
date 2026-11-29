#!/usr/bin/env python3
"""Figures 1-5 of the report.

Figure 1  structure panels rendered with 3Dmol.js (Scripts/figure1_3dmol.html), labelled here
Figure 2  structural seed alignment, residues placed differently by MUSCLE, HMM logo
Figure 3  MCC across E-value thresholds, both models, both folds, both score types
Figure 4  per-sequence full-sequence E-values of the two models against each other
Figure 5  Swiss-Prot scan: taxonomy of the predicted proteins, Kunitz domains per protein

Usage: python3 Scripts/make_figures.py --processed Data/Processed --results Results
Figure 1 is skipped when Results/Figures/panels/figure1_panels_3dmol.png does not exist yet.
"""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic", "mathtext.bf": "sans:bold", "mathtext.cal": "sans:italic",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "legend.frameon": False,
    "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.size": 3, "ytick.major.size": 3, "lines.linewidth": 1.2,
    "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300,
})
MODEL_LABEL = {"structure_based": "Structure-based HMM", "sequence_based": "Sequence-based HMM"}
MODEL_COLOR = {"structure_based": "#1f77b4", "sequence_based": "#d95f02"}
SCORE_LABEL = {"full": "Full-sequence E-value", "dom": "Best-domain E-value"}
# Clustal X colour scheme (by residue class)
CLUSTAL = {**{a: "#80a0f0" for a in "AILMFWV"}, **{a: "#f01505" for a in "KR"}, **{a: "#c048c0" for a in "DE"},
           **{a: "#15c015" for a in "NQST"}, "C": "#f08080", "G": "#f09048", "P": "#c0c000",
           **{a: "#15a4a4" for a in "HY"}}
LOGO_COLOR = {**{a: "#1f3fbf" for a in "AILMFWV"}, **{a: "#d62728" for a in "KR"}, **{a: "#9467bd" for a in "DE"},
              **{a: "#2ca02c" for a in "NQST"}, "C": "#e6a800", "G": "#ff7f0e", "P": "#8c8c00",
              **{a: "#17becf" for a in "HY"}}
AMINO = "ACDEFGHIKLMNPQRSTVWY"


def panel_label(ax, letter, x=-0.12, y=1.04):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


def save(fig, out, name):
    for ext in ("pdf", "png"):
        fig.savefig(out / f"{name}.{ext}", bbox_inches="tight", pad_inches=0.02,
                    metadata={"CreationDate": None} if ext == "pdf" else None)   # reproducible files
    plt.close(fig)


def read_fasta(path):
    seqs, key = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            key = line[1:].split()[0]
            seqs[key] = ""
        elif key:
            seqs[key] += line
    return seqs


def load_class(results, model):
    rows = {}
    for k in (1, 2):
        for line in open(Path(results) / "class" / f"{model}_fold{k}.class"):
            if line.startswith("#"):
                continue
            ident, label, full, dom = line.rstrip("\n").split("\t")
            rows[ident.split("|")[1]] = (int(label), float(full), float(dom), k)
    return rows


# ---------------------------------------------------------------- Figure 1
def figure1(results, out):
    """Label the two structure panels rendered by Scripts/figure1_3dmol.html (one PNG, a | b)."""
    panels = Path(results) / "Figures" / "panels"
    png = panels / "figure1_panels_3dmol.png"
    if not png.exists():
        print("Figure 1: rendered panels not found, skipped")
        return
    lab = json.load(open(panels / "fig1_labels.json"))
    w, h = lab["image_size"]
    img = plt.imread(png)
    assert img.shape[1] == 2 * w and img.shape[0] == h, "panel image size does not match fig1_labels.json"
    pt = {(p["resi"], p["atom"]): (p["x"], p["y"]) for p in lab["b"]}
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 4.25), gridspec_kw={"wspace": 0.0})
    for ax, k in zip(axes, (0, 1)):
        ax.imshow(img[:, k * w:(k + 1) * w], interpolation="lanczos")
        ax.set_xlim(0, w)
        ax.set_ylim(h, 0)
        ax.axis("off")
    for ax in axes:
        for resi, text, dx, dy in ((0, "N", 40, 40), (58, "C", -120, 20)):
            x, y = pt[(resi, "CA")]
            ax.text(x + dx, y + dy, text, fontsize=8, fontweight="bold", color="black")
    # disulfides: label at the midpoint of the two sulfur atoms
    offsets = {(5, 55): (300, 30), (14, 38): (330, -40), (30, 51): (-330, -20)}
    for (a, b), (dx, dy) in offsets.items():
        (xa, ya), (xb, yb) = pt[(a, "SG")], pt[(b, "SG")]
        x, y = (xa + xb) / 2, (ya + yb) / 2
        axes[1].annotate(f"C{a}\u2013C{b}", xy=(x, y), xytext=(x + dx, y + dy), fontsize=7.5,
                         ha="left" if dx > 0 else "right", va="center",
                         arrowprops=dict(arrowstyle="-", lw=0.6, color="0.2", shrinkA=0, shrinkB=3))
    x, y = pt[(15, "CA")]
    axes[1].annotate("M15 (P1)", xy=(x, y), xytext=(x - 330, y + 10), fontsize=7.5, ha="right", va="center",
                     arrowprops=dict(arrowstyle="-", lw=0.6, color="0.2", shrinkA=0, shrinkB=3))
    handles = [Rectangle((0, 0), 1, 1, color=c) for c in ("#cc4538", "#428cc7", "#9e9e9e", "#edbf1a")]
    axes[1].legend(handles, ["\u03b1-helix", "\u03b2-strand", "other", "disulfide (S)"], loc="lower left",
                   fontsize=7, handlelength=1.0, handleheight=0.8, borderaxespad=0.2)
    panel_label(axes[0], "a", x=0.0, y=0.96)
    panel_label(axes[1], "b", x=0.0, y=0.96)
    save(fig, out, "Figure1_structures")


# ---------------------------------------------------------------- Figure 2
def hmm_map(path):
    """Alignment column (1-based) of each match state, from the MAP field of the HMM file."""
    cols, inside = [], False
    for line in open(path):
        if line.startswith("HMM "):
            inside = True
            continue
        if not inside:
            continue
        f = line.split()
        if f and f[0].isdigit() and len(f) >= 26:
            cols.append(int(f[21]))
    return cols


def read_logo(path):
    heights = []
    for line in open(path):
        if line.startswith("Indel values"):
            break  # only the "Residue heights" block
        f = line.split()
        if f and f[0].endswith(":") and f[0][:-1].isdigit():
            heights.append([float(x) for x in f[1:21]])
    return np.array(heights)


def misplaced_residues(structural, sequence):
    """(sequence, residue index) of residues whose structurally equivalent pairs MUSCLE breaks."""
    def col_maps(aln, equivalent_only):
        m = {}
        for name, s in aln.items():
            i, d = 0, {}
            for col, c in enumerate(s):
                if c != "-":
                    if not equivalent_only or c.isupper():
                        d[col] = i
                    i += 1
            m[name] = d
        return m
    st, sq = col_maps(structural, True), col_maps(sequence, False)
    sq_inv = {n: {i: c for c, i in d.items()} for n, d in sq.items()}
    broken = {}
    for a, b in itertools.combinations(sorted(structural), 2):
        for col in set(st[a]) & set(st[b]):
            ia, ib = st[a][col], st[b][col]
            if sq_inv[a][ia] != sq_inv[b][ib]:
                broken[(a, ia)] = broken.get((a, ia), 0) + 1
                broken[(b, ib)] = broken.get((b, ib), 0) + 1
    # a residue is marked when MUSCLE separates it from most of its structural partners
    half = (len(structural) - 1) / 2
    return {key for key, n in broken.items() if n > half}


def draw_letter(ax, letter, x, y, height, color, width=0.92):
    if height <= 0.004:
        return
    fp = FontProperties(family="sans-serif", weight="bold")
    tp = TextPath((0, 0), letter, size=1, prop=fp)
    bb = tp.get_extents()
    t = (Affine2D().translate(-bb.x0, -bb.y0)
         .scale(width / bb.width, height / bb.height).translate(x - width / 2, y))
    ax.add_patch(PathPatch(t.transform_path(tp), facecolor=color, edgecolor="none"))


def figure2(processed, results, out):
    st = read_fasta(Path(processed) / "kunitz_seeds_pdbefold.ali")
    sq = read_fasta(Path(processed) / "seeds_muscle5.afa")
    bad = misplaced_residues(st, sq)
    names = list(st)
    ncol = len(st[names[0]])
    logo = read_logo(Path(results) / "structure_based_logo.txt")
    mapcols = hmm_map(Path(processed) / "structure_based.hmm")
    assert len(mapcols) == len(logo), "logo length and MAP length differ"

    fig = plt.figure(figsize=(7.0, 3.55))
    ax = fig.add_axes([0.085, 0.36, 0.905, 0.6])
    for r, name in enumerate(names):
        i = 0
        for c, aa in enumerate(st[name]):
            y = len(names) - 1 - r
            if aa == "-":
                continue
            up = aa.isupper()
            col = CLUSTAL.get(aa.upper(), "#dddddd") if up else "#ececec"
            ax.add_patch(Rectangle((c, y), 1, 1, facecolor=col, edgecolor="none", alpha=0.85 if up else 1))
            ax.text(c + 0.5, y + 0.5, aa, ha="center", va="center", fontsize=5.3, family="DejaVu Sans Mono",
                    color="black" if up else "#8a8a8a")
            if (name, i) in bad:
                ax.add_patch(Rectangle((c + 0.06, y + 0.06), 0.88, 0.88, fill=False, edgecolor="black", lw=0.9))
            i += 1
    ax.set_xlim(0, ncol)
    ax.set_ylim(0, len(names))
    ax.set_yticks([len(names) - 0.5 - r for r in range(len(names))])
    ax.set_yticklabels(names, family="DejaVu Sans Mono", fontsize=6.5)
    ax.tick_params(axis="x", bottom=False, labelbottom=False)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(axis="y", length=0)
    panel_label(ax, "a", x=-0.085, y=1.0)

    lax = fig.add_axes([0.085, 0.07, 0.905, 0.25], sharex=ax)
    for pos, col in enumerate(mapcols):
        y0 = 0.0
        order = np.argsort(logo[pos])
        for k in order:
            hgt = logo[pos][k]
            draw_letter(lax, AMINO[k], col - 0.5, y0, hgt, LOGO_COLOR.get(AMINO[k], "black"))
            y0 += hgt
    lax.set_xlim(0, ncol)
    lax.set_ylim(0, math.ceil(max(logo.sum(axis=1)) + 0.2))
    lax.set_ylabel("bits", labelpad=2)
    ticks = [c for i, c in enumerate(mapcols) if (i + 1) in (1, 10, 20, 30, 40, 50, 59)]
    lax.set_xticks([c - 0.5 for c in ticks])
    lax.set_xticklabels([str(i + 1) for i, c in enumerate(mapcols) if (i + 1) in (1, 10, 20, 30, 40, 50, 59)])
    lax.set_xlabel("match state of the structure-based HMM (placed under its alignment column)", labelpad=2)
    for s in ("top", "right"):
        lax.spines[s].set_visible(False)
    panel_label(lax, "b", x=-0.085, y=0.95)
    save(fig, out, "Figure2_seed_alignment")


# ---------------------------------------------------------------- Figure 3
def figure3(results, out):
    """MCC against the E-value threshold; one panel per E-value type.

    Folds are distinguished by grey level, models by marker and line style. The threshold
    selected on each fold (identical for the two models, checked below) is marked by an arrow."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
    ev = json.load(open(Path(results) / "evaluation.json"))
    fold_col = {1: "black", 2: "0.58"}
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.55), sharey=True, gridspec_kw={"wspace": 0.12})
    lo = min(r["MCC"] for m in MODEL_LABEL for s in ("full", "dom") for k in "12" for r in ev[m][s]["sweep"][k])
    for ax, score, letter in zip(axes, ("full", "dom"), "ab"):
        for k in (1, 2):
            for model in ("structure_based", "sequence_based"):
                sw = ev[model][score]["sweep"][str(k)]
                x, y = [r["thr"] for r in sw], [r["MCC"] for r in sw]
                if model == "structure_based":
                    ax.plot(x, y, color=fold_col[k], lw=0.9, marker="o", ms=3.0, zorder=3)
                else:
                    ax.plot(x, y, color=fold_col[k], lw=0.8, ls=(0, (3.5, 2)), marker="s", ms=5.2,
                            mfc="none", mec=fold_col[k], mew=0.75, zorder=4)
            sel = {m: ev[m][score]["cv"][f"train{k}_test{3 - k}"]["thr"] for m in MODEL_LABEL}
            assert len(set(sel.values())) == 1, "selected thresholds differ between the models"
            t = sel["structure_based"]
            top = max(r["MCC"] for m in MODEL_LABEL for r in ev[m][score]["sweep"][str(k)] if r["thr"] == t)
            ax.annotate("", xy=(t, top + 0.0022), xytext=(t, top + 0.0085),
                        arrowprops=dict(arrowstyle="-|>", color=fold_col[k], lw=0.8, mutation_scale=7,
                                        shrinkA=0, shrinkB=0))
        ax.set_xscale("log")
        ax.set_xlim(0.25, 4e-13)                       # most permissive threshold on the left
        ax.xaxis.set_major_locator(FixedLocator([10.0 ** -i for i in range(1, 13)]))
        ax.xaxis.set_major_formatter(FuncFormatter(
            lambda v, _: f"$10^{{-{round(-math.log10(v))}}}$" if round(-math.log10(v)) % 2 else ""))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_xlabel("E-value threshold")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.text(0.0, 1.06, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
        ax.text(0.06, 1.06, SCORE_LABEL[score], transform=ax.transAxes, fontsize=8, va="bottom")
    axes[0].set_ylabel("MCC")
    axes[0].set_ylim(math.floor(lo * 100) / 100 - 0.003, 1.012)
    handles = [plt.Line2D([], [], color="black", lw=0.9, marker="o", ms=3.0, label="structure-based"),
               plt.Line2D([], [], color="black", lw=0.8, ls=(0, (3.5, 2)), marker="s", ms=5.2, mfc="none",
                          mew=0.75, label="sequence-based"),
               plt.Line2D([], [], color="black", lw=1.6, label="fold 1"),
               plt.Line2D([], [], color="0.58", lw=1.6, label="fold 2")]
    axes[1].legend(handles=handles, loc="lower left", ncol=1, handlelength=2.4, borderaxespad=0.2)
    save(fig, out, "Figure3_MCC_vs_threshold")


# ---------------------------------------------------------------- Figure 4
def figure4(results, interpro, out):
    S, Q = load_class(results, "structure_based"), load_class(results, "sequence_based")
    ipr = {r["Entry"]: r for r in csv.DictReader(open(interpro), delimiter="\t")}
    ev = json.load(open(Path(results) / "evaluation.json"))
    # thresholds applied to test fold 1 and test fold 2 (identical for the two models, checked)
    thr = {1: ev["structure_based"]["full"]["cv"]["train2_test1"]["thr"],
           2: ev["structure_based"]["full"]["cv"]["train1_test2"]["thr"]}
    assert thr == {1: ev["sequence_based"]["full"]["cv"]["train2_test1"]["thr"],
                   2: ev["sequence_based"]["full"]["cv"]["train1_test2"]["thr"]}
    tlines = sorted({-math.log10(v) for v in thr.values()})

    def pts(selector):
        keys = [k for k in S if selector(k)]
        return keys, np.array([-math.log10(S[k][1]) for k in keys]), np.array([-math.log10(Q[k][1]) for k in keys])

    pos_k, pos_x, pos_y = pts(lambda k: S[k][0] == 1)
    neg_k, neg_x, neg_y = pts(lambda k: S[k][0] == 0 and k not in ipr and (S[k][1] < 10 or Q[k][1] < 10))
    ipr_k, ipr_x, ipr_y = pts(lambda k: S[k][0] == 0 and k in ipr)

    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.3), gridspec_kw={"wspace": 0.28})
    for ax, lim, letter in zip(axes, (195, 8.5), "ab"):
        ax.plot([-2, lim], [-2, lim], color="0.75", lw=0.7, zorder=1)
        for t in tlines:
            ax.axvline(t, color="0.35", ls=":", lw=0.8, zorder=1)
            ax.axhline(t, color="0.35", ls=":", lw=0.8, zorder=1)
        ax.scatter(neg_x, neg_y, s=12, facecolor="white", edgecolor="0.45", lw=0.7, zorder=2,
                   label=f"negatives with a hit, no InterPro Kunitz annotation (n = {len(neg_k)})")
        ax.scatter(ipr_x, ipr_y, s=16, marker="D", facecolor="#e08214", edgecolor="black", lw=0.4, zorder=3,
                   label=f"negatives with InterPro Kunitz annotation (n = {len(ipr_k)})")
        ax.scatter(pos_x, pos_y, s=11, facecolor="#2166ac", edgecolor="none", alpha=0.85, zorder=4,
                   label=f"positives (PF00014, n = {len(pos_k)})")
        ax.set_xlim(-9 if letter == "a" else -1.6, lim)
        ax.set_ylim(-9 if letter == "a" else -1.6, lim)
        ax.set_aspect("equal")
        ax.set_xlabel("structure-based HMM, −log$_{10}$ E")
        ax.set_ylabel("sequence-based HMM, −log$_{10}$ E")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        panel_label(ax, letter, x=-0.2)
    # region enlarged in panel b (drawn above the points; panel a starts at -9 so that all four edges show)
    axes[0].add_patch(Rectangle((-1.6, -1.6), 8.5 + 1.6, 8.5 + 1.6, fill=False, lw=0.9, ls=(0, (3, 1.5)),
                                edgecolor="black", zorder=6))
    axes[0].text(11.5, -5.0, "b", fontsize=7, fontweight="bold", va="center", ha="left")
    # labels in the zoomed panel
    notes = {"P56409": ("ornithodorin", 0.9, -1.0), "Q8WPG5": ("savignin", -1.9, 0.75),
             "A0A1Q1NL17": ("HA11", 0.45, -0.75),
             "O62247": ("no hit in either model:\nbli-5 × 2, TAP, Ra-KLP", 4.35, 0.25)}
    for acc, (text, dx, dy) in notes.items():
        x, y = -math.log10(S[acc][1]), -math.log10(Q[acc][1])
        axes[1].annotate(text, xy=(x, y), xytext=(x + dx, y + dy), fontsize=6.5,
                         arrowprops=dict(arrowstyle="-", lw=0.5, color="0.3", shrinkA=0, shrinkB=2))
    for k, t in ((1, -math.log10(thr[1])), (2, -math.log10(thr[2]))):
        axes[1].text(t + 0.1, 8.2, f"$10^{{-{round(t)}}}$\n(fold {k})", fontsize=6.5, va="top")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h[::-1], l[::-1], loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.07), columnspacing=1.0,
               handletextpad=0.3)
    save(fig, out, "Figure4_evalue_scatter")


# ---------------------------------------------------------------- Figure 5
def figure5(results, out):
    """Swiss-Prot scan with the structure-based HMM: (a) taxonomic groups of the predicted proteins,
    (b) Kunitz domains per protein (model hits passing the threshold) and BPTI/Kunitz DOMAIN
    features of the same UniProt entries."""
    scan = json.load(open(Path(results) / "swissprot_scan" / "summary.json"))
    s = scan["models"]["structure_based"]
    blue = MODEL_COLOR["structure_based"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 3.1), gridspec_kw={"width_ratios": [1.15, 1], "wspace": 0.55})
    # (a) groups ordered by phylum total, subgroups by size
    tax = s["taxonomy"]
    tot = {}
    for t in tax:
        tot[t["group"]] = tot.get(t["group"], 0) + t["n"]
    tax = sorted(tax, key=lambda t: (-tot[t["group"]], t["group"], -t["n"], t["subgroup"]))
    y, labels, gaps, prev, pos = [], [], [], None, 0.0
    for t in tax:
        if prev is not None and t["group"] != prev:
            pos += 0.6
        y.append(pos)
        labels.append(t["subgroup"])
        prev = t["group"]
        pos += 1
    y = np.array(y)
    n = np.array([t["n"] for t in tax])
    ax.barh(y, n, height=0.72, color=blue, edgecolor="white", linewidth=0.6)
    for yy, v in zip(y, n):
        ax.text(v + 2, yy, str(v), va="center", ha="left", fontsize=6.5)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=6.5)
    ax.set_ylim(y.max() + 0.7, -0.7)
    ax.set_xlim(0, max(n) * 1.15)
    ax.set_xlabel("proteins")
    ax.tick_params(axis="y", length=0)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    # phylum names to the left of their subgroups
    for g in tot:
        ys = [yy for yy, t in zip(y, tax) if t["group"] == g]
        ax.text(-0.42, (min(ys) + max(ys)) / 2, f"{g} ({tot[g]})", transform=ax.get_yaxis_transform(),
                ha="right", va="center", fontsize=6.5, fontweight="bold")
        if len(ys) > 1:
            ax.plot([-0.4, -0.4], [min(ys) - 0.3, max(ys) + 0.3], transform=ax.get_yaxis_transform(),
                    color="0.4", lw=0.6, clip_on=False)
    panel_label(ax, "a", x=-0.95, y=1.0)
    # (b) domains per protein: model vs UniProt DOMAIN features (same proteins)
    model = {int(k): v for k, v in s["domains_per_protein"].items()}
    uni = {}
    for r in s["domains_vs_uniprot_features"]:
        uni[r["uniprot"]] = uni.get(r["uniprot"], 0) + r["n"]
    ks = sorted(set(model) | set(uni))
    x = np.arange(len(ks))
    w = 0.38
    mv = np.array([model.get(k, 0) for k in ks])
    uv = np.array([uni.get(k, 0) for k in ks])
    bx.bar(x - w / 2 - 0.02, mv, w, color=blue, label="structure-based HMM ($E\\leq10^{-3}$)")
    bx.bar(x + w / 2 + 0.02, uv, w, facecolor="white", edgecolor="0.25", linewidth=0.7,
           label="UniProt BPTI/Kunitz DOMAIN features")
    # value labels pushed outwards from the pair of bars so that neighbouring labels do not collide
    for xx, v in zip(x - 0.08, mv):
        if v:
            bx.text(xx, v + 4, str(v), ha="right", va="bottom", fontsize=6)
    for xx, v in zip(x + 0.08, uv):
        if v:
            bx.text(xx, v + 4, str(v), ha="left", va="bottom", fontsize=6, color="0.25")
    bx.set_xticks(x)
    bx.set_xticklabels([str(k) for k in ks])
    bx.set_xlabel("Kunitz domains per protein")
    bx.set_ylabel("proteins")
    bx.set_ylim(0, max(mv.max(), uv.max()) * 1.38)
    for sp in ("top", "right"):
        bx.spines[sp].set_visible(False)
    bx.legend(loc="upper right", handlelength=1.2, borderaxespad=0.2)
    panel_label(bx, "b", x=-0.2, y=1.0)
    save(fig, out, "Figure5_swissprot")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--processed", default="Data/Processed")
    ap.add_argument("--results", default="Results")
    ap.add_argument("--interpro", default="Data/Raw/uniprot/interpro_kunitz_without_PF00014.tsv")
    a = ap.parse_args()
    out = Path(a.results) / "Figures"
    out.mkdir(parents=True, exist_ok=True)
    figure1(a.results, out)
    figure2(a.processed, a.results, out)
    figure3(a.results, out)
    figure4(a.results, a.interpro, out)
    if (Path(a.results) / "swissprot_scan" / "summary.json").exists():
        figure5(a.results, out)
    print("figures written to", out)


if __name__ == "__main__":
    main()
