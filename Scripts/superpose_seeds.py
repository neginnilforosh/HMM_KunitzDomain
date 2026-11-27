#!/usr/bin/env python3
"""Superpose the ten seed domains on BPTI (1T8L:B) for Figure 1.

Residue equivalences come from the PDBeFold alignment (kunitz_seeds_pdbefold.ali):
upper-case residues are structurally equivalent positions. Each chain is fitted to the
reference by least squares (Kabsch) over the C-alpha atoms of the columns that are upper
case in both chains (51 per chain), and the same rotation and translation are applied to
all atoms of the seed residues. All chains are then placed in a common display frame
(principal axes of the reference). The RMSDs are written to the JSON file; they reproduce
the PDBeFold pairwise RMSDs to 1T8L:B (Results/pdbefold/run2_10chains_summary.tsv).

Outputs: <outdir>/<PDBID>_<CHAIN>.pdb (superposed seed residues, all atoms) and <json>.

Usage: python3 Scripts/superpose_seeds.py --ali Data/Processed/kunitz_seeds_pdbefold.ali \
           --pdb-dir Data/Raw/pdb_structures --outdir Results/structures \
           --json Results/superposition.json
"""
import argparse
import json
from pathlib import Path

import numpy as np

THREE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
         "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
         "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M"}
REFERENCE = "1T8L:B"


def read_ali(path):
    seqs, key = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            key = line[1:].split()[0]
            seqs[key] = ""
        elif key:
            seqs[key] += line
    return seqs


def read_residues(pdb_file, chain):
    """Protein residues of one chain (first model, altloc ' ' or 'A'), in file order."""
    residues, index = [], {}
    for line in open(pdb_file):
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")) or line[21] != chain:
            continue
        resn, alt = line[17:20], line[16]
        if resn not in THREE or alt not in (" ", "A"):
            continue
        key = (int(line[22:26]), line[26])
        if key not in index:
            index[key] = len(residues)
            residues.append({"key": key, "aa": THREE[resn], "atoms": []})
        residues[index[key]]["atoms"].append(line[:16] + " " + line[17:].rstrip("\n"))
    for r in residues:
        r["ca"] = next((np.array([float(a[30:38]), float(a[38:46]), float(a[46:54])])
                        for a in r["atoms"] if a[12:16].strip() == "CA"), None)
    return [r for r in residues if r["ca"] is not None]


def kabsch(P, Q):
    """Rotation R and translation t minimising |R P + t - Q| (rows are points)."""
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ali", required=True)
    ap.add_argument("--pdb-dir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--json", required=True)
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    ali = read_ali(a.ali)
    chains = {}
    for name, aligned in ali.items():
        code, ch = name.split(":")
        res = read_residues(Path(a.pdb_dir) / f"{code}.pdb", ch)
        chain_seq = "".join(r["aa"] for r in res)
        seed = aligned.replace("-", "").upper()
        start = chain_seq.find(seed)
        if start < 0:
            raise SystemExit(f"{name}: seed sequence not found in the coordinate file")
        res = res[start:start + len(seed)]
        col2res, i = {}, 0
        for col, c in enumerate(aligned):
            if c != "-":
                if c.isupper():
                    col2res[col] = res[i]
                i += 1
        chains[name] = {"residues": res, "col2res": col2res}

    ref = chains[REFERENCE]
    # Display frame: centre on the reference C-alpha atoms and rotate them onto their principal
    # axes (first axis vertical). Signs: the Cys14 side (reactive loop) points up and the first
    # residue lies on the right. This only orients the picture; it does not change any RMSD.
    ref_ca = np.array([r["ca"] for r in ref["residues"]])
    centre = ref_ca.mean(axis=0)
    _, vecs = np.linalg.eigh(np.cov((ref_ca - centre).T))
    y_axis, x_axis = vecs[:, 2], vecs[:, 1]
    cys14 = next(r["ca"] for r in ref["residues"] if r["key"][0] == 14)
    if (cys14 - centre) @ y_axis < 0:
        y_axis = -y_axis
    if (ref_ca[0] - centre) @ x_axis < 0:
        x_axis = -x_axis
    frame = np.array([x_axis, y_axis, np.cross(x_axis, y_axis)])
    report = {"reference": REFERENCE, "chains": {}}
    for name, d in chains.items():
        cols = sorted(set(d["col2res"]) & set(ref["col2res"]))
        P = np.array([d["col2res"][c]["ca"] for c in cols])
        Q = np.array([ref["col2res"][c]["ca"] for c in cols])
        R, t = kabsch(P, Q)
        rmsd = float(np.sqrt(((P @ R.T + t - Q) ** 2).sum(axis=1).mean()))
        R, t = frame @ R, frame @ (t - centre)  # superpose, then move into the display frame
        code, ch = name.split(":")
        with open(out / f"{code}_{ch}.pdb", "w") as fh:
            fh.write(f"REMARK   {name} superposed on {REFERENCE} over {len(cols)} CA atoms, "
                     f"RMSD {rmsd:.3f} A\n")
            n = 0
            for r in d["residues"]:
                for line in r["atoms"]:
                    xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]) @ R.T + t
                    n += 1
                    fh.write(f"ATOM  {n:5d}{line[11:30]}{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{line[54:]}\n")
            fh.write("TER\nEND\n")
        first, last = d["residues"][0]["key"], d["residues"][-1]["key"]
        ca_sum = np.array([r["ca"] for r in d["residues"]]) @ R.T + t
        report["chains"][name] = {
            "n_aligned_ca": len(cols),
            "rmsd_to_reference_A": round(rmsd, 3),
            "residues": f"{first[0]}{first[1].strip()}-{last[0]}{last[1].strip()}",
            "first_residue": [first[0], first[1].strip()],
            "last_residue": [last[0], last[1].strip()],
            "n_residues": len(d["residues"]),
            # x' = R x + t maps the deposited coordinates to the superposed display frame
            "rotation": [[round(v, 6) for v in row] for row in R.tolist()],
            "translation": [round(v, 4) for v in t.tolist()],
            "ca_coordinate_sum": [round(v, 2) for v in ca_sum.sum(axis=0).tolist()],
        }
    json.dump(report, open(a.json, "w"), indent=1)
    for name, v in report["chains"].items():
        print(f"{name}  {v['n_residues']:3d} residues  RMSD {v['rmsd_to_reference_A']:.3f} A over {v['n_aligned_ca']} CA")


if __name__ == "__main__":
    main()
