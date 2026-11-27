#!/usr/bin/env python3
"""Agreement between the structural (PDBeFold) and the sequence (MUSCLE) seed alignment.

Reference pairs are the residue pairs that PDBeFold marks as structurally equivalent
(upper-case residues in the same column). The score is the fraction of these pairs that
MUSCLE places in the same column (sum-of-pairs agreement).

Usage: python3 Scripts/alignment_agreement.py --structural Data/Processed/kunitz_seeds_pdbefold.ali \
           --sequence Data/Processed/seeds_muscle5.afa --out Results/alignment_agreement.json
"""
import argparse
import itertools
import json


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


def residue_pairs(aln, equivalent_only):
    col2res = {}
    for name, s in aln.items():
        i, m = 0, {}
        for col, ch in enumerate(s):
            if ch != "-":
                if not equivalent_only or ch.isupper():
                    m[col] = i
                i += 1
        col2res[name] = m
    pairs = set()
    for a, b in itertools.combinations(sorted(aln), 2):
        for col in set(col2res[a]) & set(col2res[b]):
            pairs.add((a, b, col2res[a][col], col2res[b][col]))
    return pairs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--structural", required=True)
    ap.add_argument("--sequence", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    st, sq = read_fasta(a.structural), read_fasta(a.sequence)
    assert sorted(st) == sorted(sq), "the two alignments must contain the same sequences"
    for k in st:
        assert st[k].replace("-", "").upper() == sq[k].replace("-", "").upper(), k
    ref = residue_pairs(st, equivalent_only=True)
    ref_all = residue_pairs(st, equivalent_only=False)
    test = residue_pairs(sq, equivalent_only=False)
    ncols = sum(1 for c in range(len(next(iter(st.values())))) if all(s[c].isupper() for s in st.values()))
    out = {
        "n_sequences": len(st),
        "structurally_equivalent_columns_all_chains": ncols,
        "equivalent_pairs": len(ref),
        "equivalent_pairs_reproduced_by_muscle": len(ref & test),
        "fraction_reproduced": round(len(ref & test) / len(ref), 4),
        "all_pdbefold_pairs": len(ref_all),
        "all_pairs_reproduced_by_muscle": len(ref_all & test),
    }
    json.dump(out, open(a.out, "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
