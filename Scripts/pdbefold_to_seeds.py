#!/usr/bin/env python3
"""Turn the PDBeFold FASTA alignment into the two seed files used to build the HMMs.

PDBeFold writes one record per chain, with headers such as
">PDB:4bqd:A KD1 OF HUMAN TFPI ...". Upper-case residues are structurally equivalent
positions; lower-case residues are not aligned. The alignment is kept exactly as
PDBeFold wrote it; only the headers are shortened to PDBID:CHAIN.

Outputs
  --ali   aligned FASTA (input of hmmbuild for the structure-based HMM)
  --seqs  the same sequences without gaps, in upper case (input of MUSCLE and of the
          BLASTp seed filter)

Usage: python3 Scripts/pdbefold_to_seeds.py --fasta Results/pdbefold/run2_10chains_fasta.seq \
           --ali Data/Processed/kunitz_seeds_pdbefold.ali --seqs Data/Processed/kunitz_seeds.fasta
"""
import argparse


def read_pdbefold(path):
    recs = []
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            _, code, chain = line[1:].split()[0].split(":")
            recs.append([f"{code.upper()}:{chain}", ""])
        else:
            recs[-1][1] += line
    return recs


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--ali", required=True)
    ap.add_argument("--seqs", required=True)
    a = ap.parse_args()
    recs = read_pdbefold(a.fasta)
    lengths = {len(s) for _, s in recs}
    assert len(lengths) == 1, "all aligned records must have the same length"
    with open(a.ali, "w") as fa, open(a.seqs, "w") as fs:
        for name, s in recs:
            fa.write(f">{name}\n{s}\n")
            fs.write(f">{name}\n{s.replace('-', '').upper()}\n")
    print(f"{len(recs)} chains, {lengths.pop()} columns")


if __name__ == "__main__":
    main()
