#!/usr/bin/env python3
"""Build the cross-validation folds.

1. Positives: remove the sequences listed in contaminated_ids.txt (>=95% identity to a
   seed chain) from the CD-HIT representatives, keeping the original order.
2. Split positives and negatives into two folds by alternating records
   (records 1, 3, 5, ... -> fold 1; records 2, 4, 6, ... -> fold 2).

Usage: python3 Scripts/split_datasets.py \
         --positives Data/Processed/ok_kunitz.fasta \
         --contaminated Data/Processed/contaminated_ids.txt \
         --negatives Data/Raw/swissprot_notkunitz.fasta \
         --outdir Data/Processed
"""
import argparse
from pathlib import Path


def read_fasta(path):
    rec, header, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if header is not None:
                    rec.append((header, "".join(seq)))
                header, seq = line.rstrip("\n"), []
            elif line.strip():
                seq.append(line.strip())
    if header is not None:
        rec.append((header, "".join(seq)))
    return rec


def write_fasta(records, path, width=60):
    with open(path, "w") as fh:
        for header, seq in records:
            fh.write(header + "\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--positives", required=True)
ap.add_argument("--contaminated", required=True)
ap.add_argument("--negatives", required=True)
ap.add_argument("--outdir", default="Data/Processed")
a = ap.parse_args()
out = Path(a.outdir)

drop = {l.strip() for l in open(a.contaminated) if l.strip()}
pos = [r for r in read_fasta(a.positives) if r[0][1:].split()[0] not in drop]
write_fasta(pos, out / "ok_kunitz_clean.fasta")
neg = read_fasta(a.negatives)
for name, recs in (("pos", pos), ("neg", neg)):
    write_fasta(recs[0::2], out / f"{name}_1.fasta")
    write_fasta(recs[1::2], out / f"{name}_2.fasta")
print(f"positives: {len(pos)} ({len(pos[0::2])} + {len(pos[1::2])}); "
      f"negatives: {len(neg)} ({len(neg[0::2])} + {len(neg[1::2])}); removed {len(drop)} seed-similar positives")
