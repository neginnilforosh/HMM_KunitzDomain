#!/usr/bin/env python3
"""Select candidate seed chains for the structural alignment.

Input : the CD-HIT 90% representatives of the PF00014-annotated PDB chains
        (Data/Processed/kunitz_pdb_nr90.fasta, 35 chains).
Rule  : keep a representative when its chain is a single Kunitz domain, i.e.
        45-80 residues long (no long flanking regions, no protease chains) and
        exactly six cysteines (the three Kunitz disulfides).
Output: a PDBeFold "List of PDB codes" file (code:chain, one per line) and the
        matching FASTA file.

The 11 candidates were aligned with PDBeFold (run 1). 1D0D:A was a structural
outlier (consensus RMSD 2.71 A, the other ten 0.49-0.95 A), so the final seed set
is the remaining ten chains (run 2). Use --exclude to reproduce that set.

Usage:
  python3 Scripts/select_seeds.py --nr90 Data/Processed/kunitz_pdb_nr90.fasta \
      --list Data/Processed/seed_candidates_pdbefold.txt \
      --fasta Data/Processed/seed_candidates.fasta
  python3 Scripts/select_seeds.py --nr90 Data/Processed/kunitz_pdb_nr90.fasta \
      --exclude 1D0D_A --list Data/Processed/kunitz_seeds_pdbefold.txt \
      --fasta Data/Processed/kunitz_seeds_nr90.fasta
"""
import argparse


def read_fasta(path):
    records, name = [], None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                records.append([name, ""])
            elif name is not None:
                records[-1][1] += line
    return records


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--nr90", required=True)
    ap.add_argument("--min-len", type=int, default=45)
    ap.add_argument("--max-len", type=int, default=80)
    ap.add_argument("--cys", type=int, default=6)
    ap.add_argument("--exclude", nargs="*", default=[], help="chain IDs to drop, e.g. 1D0D_A")
    ap.add_argument("--list", required=True, help="output PDBeFold list file")
    ap.add_argument("--fasta", required=True, help="output FASTA file")
    a = ap.parse_args()

    keep = [(n, s) for n, s in read_fasta(a.nr90)
            if a.min_len <= len(s) <= a.max_len and s.count("C") == a.cys and n not in a.exclude]
    # longest first, as submitted to PDBeFold
    keep.sort(key=lambda r: -len(r[1]))
    with open(a.list, "w") as fh:
        for n, _ in keep:
            code, chain = n.split("_")
            fh.write(f"{code.lower()}:{chain}\n")
    with open(a.fasta, "w") as fh:
        for n, s in keep:
            fh.write(f">{n}\n{s}\n")
    print(f"{len(keep)} chains:", " ".join(n for n, _ in keep))


if __name__ == "__main__":
    main()
