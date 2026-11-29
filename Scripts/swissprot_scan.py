#!/usr/bin/env python3
"""Consistency test and Swiss-Prot scan (report Sections 2.4, 2.9, 3.1 and 3.6).

Consistency test: E-values of the 10 training sequences under each model (hmmsearch -Z set to the
size of the Swiss-Prot scan database, Results/consistency/).

Swiss-Prot scan: both HMMs searched against the whole of Swiss-Prot without fragments
(Results/swissprot_scan/<model>.tbl / .domtbl). At the final threshold a protein is predicted to
contain the domain when its full-sequence E-value passes, and each of its domains with an
independent E-value (i-Evalue) that passes is counted as a Kunitz domain. The predictions are
compared with the Pfam PF00014 cross-references, the InterPro Kunitz entries and the BPTI/Kunitz
DOMAIN features of UniProt, and the predicted proteins are grouped by taxonomy.

The final threshold is the one with the highest MCC on the two folds together (sum of the two
confusion matrices of Results/evaluation.json, full-sequence E-values; ties go to the stricter
threshold).

Usage: python3 Scripts/swissprot_scan.py --processed Data/Processed --results Results \
           --lineage Data/Raw/uniprot/kunitz_lineage.tsv --out Results/swissprot_scan/summary.json
"""
import argparse
import collections
import csv
import json
import math
import re
from pathlib import Path

MODELS = ["structure_based", "sequence_based"]
KUNITZ_IPR = ("IPR002223", "IPR036880")


def read_tbl(path):
    hits = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        c = line.split()
        hits[c[0]] = {"full_E": float(c[4]), "bits": float(c[5]), "dom_E": float(c[7]), "n_dom_reported": int(c[17])}
    return hits


def read_domtbl(path):
    doms = collections.defaultdict(list)
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        c = line.split()
        doms[c[0]].append({"i_E": float(c[12]), "c_E": float(c[11]), "bits": float(c[13]),
                           "from": int(c[17]), "to": int(c[18])})
    return doms


def headers(path):
    out = {}
    for line in open(path):
        if line.startswith(">"):
            ident, _, desc = line[1:].rstrip("\n").partition(" ")
            m = re.match(r"(.*?) OS=(.*?) OX=(\d+)", desc)
            out[ident] = {"accession": ident.split("|")[1], "entry": ident.split("|")[2],
                          "protein": m.group(1) if m else desc, "organism": m.group(2) if m else "",
                          "taxid": m.group(3) if m else ""}
    return out


def mcc(c):
    tp, fp, tn, fn = c["TP"], c["FP"], c["TN"], c["FN"]
    d = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return (tp * tn - fp * fn) / d if d else 0.0


def final_threshold(ev, model):
    sw = ev[model]["full"]["sweep"]
    rows = []
    for a, b in zip(sw["1"], sw["2"]):
        assert a["thr"] == b["thr"]
        c = {k: a[k] + b[k] for k in ("TP", "FP", "TN", "FN")}
        rows.append({"thr": a["thr"], **c, "MCC": mcc(c)})
    best = max(r["MCC"] for r in rows)
    return min((r for r in rows if abs(r["MCC"] - best) < 1e-12), key=lambda r: r["thr"]), rows


def lineage_ranks(text):
    """'cellular organisms (no rank), Eukaryota (domain), ...' -> ordered [(name, rank)]."""
    out = []
    for part in text.split(", "):
        m = re.match(r"(.+) \(([^()]+)\)$", part.strip())
        if m:
            out.append((m.group(1), m.group(2)))
    return out


def taxon_group(text):
    """Two-level group used in Table 6 and Figure 5: (major group, subgroup)."""
    lin = lineage_ranks(text)
    names = [n for n, _ in lin]
    rank = {}
    for n, r in lin:
        rank.setdefault(r, n)
    if not names:
        return ("unknown", "unknown")
    for top in ("Viruses", "Bacteria", "Archaea"):
        if top in names:
            return (top, rank.get("phylum", top))
    if "Metazoa" not in names:
        return ("Eukaryota, not Metazoa", rank.get("kingdom", rank.get("phylum", names[-1])))
    phylum = rank.get("phylum", "Metazoa, other")
    if phylum == "Chordata":
        for name, label in (("Mammalia", "Mammalia"), ("Aves", "Aves"), ("Squamata", "Squamata"),
                            ("Testudines", "Testudines"), ("Crocodylia", "Crocodylia"), ("Amphibia", "Amphibia"),
                            ("Actinopterygii", "Actinopterygii"), ("Chondrichthyes", "Chondrichthyes")):
            if name in names:
                return (phylum, label)
        return (phylum, rank.get("class", "other Chordata"))
    if phylum == "Arthropoda":
        if "Arachnida" in names:
            for name in ("Ixodida", "Araneae", "Scorpiones"):
                if name in names:
                    return (phylum, name)
            return (phylum, "other Arachnida")
        return (phylum, rank.get("class", "other Arthropoda"))
    return (phylum, rank.get("class", phylum))


def kunitz_features(ft):
    return len(re.findall(r'/note="BPTI/Kunitz inhibitor', ft or ""))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--processed", default="Data/Processed")
    ap.add_argument("--results", default="Results")
    ap.add_argument("--lineage", default="Data/Raw/uniprot/kunitz_lineage.tsv")
    ap.add_argument("--out", default="Results/swissprot_scan/summary.json")
    a = ap.parse_args()
    P, R = Path(a.processed), Path(a.results)
    ev = json.load(open(R / "evaluation.json"))
    db = headers(P / "swissprot_nofrag.fasta")
    pf = set(headers(P / "all_kunitz.fasta"))
    tsv = {r["Entry"]: r for r in csv.DictReader(open(a.lineage), delimiter="\t")}
    out = {"database": {"sequences": len(db), "pf00014": len(pf)}, "models": {}, "consistency": {}}

    # final threshold (identical for the two models, checked)
    sel = {m: final_threshold(ev, m) for m in MODELS}
    thr = sel[MODELS[0]][0]["thr"]
    assert all(sel[m][0]["thr"] == thr for m in MODELS), "final thresholds differ between the models"
    out["threshold"] = {"value": thr, "pooled_folds": {m: {k: (round(v, 4) if k == "MCC" else v)
                        for k, v in sel[m][0].items()} for m in MODELS},
                        "cv_selected": {m: {"train1_test2": ev[m]["full"]["cv"]["train1_test2"]["thr"],
                                            "train2_test1": ev[m]["full"]["cv"]["train2_test1"]["thr"]}
                                        for m in MODELS}}

    # consistency test
    seeds = [l[1:].split()[0] for l in open(P / "kunitz_seeds.fasta") if l.startswith(">")]
    for m in MODELS:
        hits = read_tbl(R / "consistency" / f"{m}_seeds.tbl")
        rows = [{"seed": s, **hits.get(s, {"full_E": None, "bits": None, "dom_E": None, "n_dom_reported": 0})}
                for s in seeds]
        out["consistency"][m] = {"seeds": rows,
                                 "detected_at_threshold": sum(1 for r in rows if r["full_E"] is not None and r["full_E"] <= thr),
                                 "max_full_E": max(r["full_E"] for r in rows if r["full_E"] is not None),
                                 "min_bits": min(r["bits"] for r in rows if r["bits"] is not None)}

    hitsets = {}
    for m in MODELS:
        hits = read_tbl(R / "swissprot_scan" / f"{m}.tbl")
        doms = read_domtbl(R / "swissprot_scan" / f"{m}.domtbl")
        pred = {i for i, h in hits.items() if h["full_E"] <= thr}
        hitsets[m] = pred
        ndom = {i: sum(1 for d in doms[i] if d["i_E"] <= thr) for i in pred}
        other = []
        for i in sorted(pred - pf, key=lambda i: hits[i]["full_E"]):
            acc = db[i]["accession"]
            t = tsv.get(acc, {})
            other.append({**db[i], "full_E": hits[i]["full_E"], "domains": ndom[i],
                          "interpro_kunitz": [x for x in KUNITZ_IPR if x in t.get("InterPro", "")],
                          "uniprot_kunitz_features": kunitz_features(t.get("Domain [FT]")) if t else None})
        missed = []
        for i in sorted(pf - pred):
            h = hits.get(i)
            missed.append({**db[i], "full_E": h["full_E"] if h else None})
        # number of domains per predicted protein, and comparison with UniProt DOMAIN features
        dist = collections.Counter(ndom.values())
        comp = collections.Counter()
        no_tsv = []
        for i in pred:
            t = tsv.get(db[i]["accession"])
            if t is None:
                no_tsv.append(db[i]["accession"])
                continue
            comp[(ndom[i], kunitz_features(t.get("Domain [FT]")))] += 1
        # taxonomy of the predicted proteins
        groups = collections.Counter()
        species = collections.Counter()
        no_lineage = []
        for i in pred:
            t = tsv.get(db[i]["accession"])
            if t is None or not t.get("Taxonomic lineage"):
                no_lineage.append(db[i]["accession"])
                groups[("unknown", "unknown")] += 1
                continue
            groups[taxon_group(t["Taxonomic lineage"])] += 1
            species[db[i]["organism"]] += 1
        out["models"][m] = {
            "hits_E10": len(hits), "predicted": len(pred), "predicted_pf00014": len(pred & pf),
            "predicted_other": other, "pf00014_missed": missed,
            "domains_total": sum(ndom.values()), "domains_per_protein": {str(k): v for k, v in sorted(dist.items())},
            "max_domains": {**db[max(ndom, key=ndom.get)], "domains": max(ndom.values())},
            "domains_vs_uniprot_features": [{"model": k[0], "uniprot": k[1], "n": v} for k, v in sorted(comp.items())],
            "domains_agree_with_uniprot": sum(v for k, v in comp.items() if k[0] == k[1]),
            "compared_with_uniprot": sum(comp.values()),
            "not_in_lineage_file": sorted(no_tsv),
            "taxonomy": [{"group": g[0], "subgroup": g[1], "n": n}
                         for g, n in sorted(groups.items(), key=lambda kv: (-kv[1], kv[0]))],
            "species": len(species), "human": species.get("Homo sapiens", 0),
            "top_species": sorted(species.items(), key=lambda kv: (-kv[1], kv[0]))[:5],
        }
    out["identical_predictions"] = hitsets[MODELS[0]] == hitsets[MODELS[1]]
    Path(a.out).write_text(json.dumps(out, indent=1))
    s = out["models"]["structure_based"]
    print(json.dumps({"threshold": thr, "database": out["database"],
                      "consistency": {m: {k: v for k, v in c.items() if k != "seeds"} for m, c in out["consistency"].items()},
                      "predicted": s["predicted"], "predicted_pf00014": s["predicted_pf00014"],
                      "other": [(o["accession"], o["protein"], o["organism"], o["full_E"]) for o in s["predicted_other"]],
                      "missed": len(s["pf00014_missed"]), "domains": s["domains_per_protein"],
                      "agree": (s["domains_agree_with_uniprot"], s["compared_with_uniprot"]),
                      "taxonomy": s["taxonomy"], "identical": out["identical_predictions"]}, indent=1))


if __name__ == "__main__":
    main()
