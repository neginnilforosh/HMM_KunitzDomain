#!/usr/bin/env bash
# Seed chains, positive and negative sets, cross-validation folds.
#
# Needs CD-HIT, BLAST+ and Python 3 (conda environment in environment.yml).
# Run from anywhere:  bash Scripts/prepare_datasets.sh
#
# Input files (Data/Raw/):
#   pdb_ids.txt               135 PDB entries. RCSB advanced search: Pfam PF00014, refinement
#                             resolution <= 3.5 A, polymer entity sequence length 45-80 residues.
#   kunitz_pdb_all.fasta      the 390 polymer chains of these entries (PDBID_CHAIN).
#   pdb_structures/           coordinate files of the 10 seed entries (Figure 1).
#   human_kunitz.fasta        UniProtKB, release 2026_01: (reviewed:true) AND (xref:pfam-PF00014) AND (organism_id:9606)  -> 18
#   nothuman_kunitz.fasta     (reviewed:true) AND (xref:pfam-PF00014) NOT (organism_id:9606)                             -> 380
#   swissprot_notkunitz.fasta (reviewed:true) NOT (xref:pfam-PF00014)                                                  -> 574,229
#   (398 + 574,229 = 574,627 entries, the whole release.)
#
# The PDBeFold step is a web service and is not scripted. Its two runs are saved in
# Results/pdbefold/ (see README.md).
set -euo pipefail
cd "$(dirname "$0")/.."
R=Data/Raw
P=Data/Processed
mkdir -p "$P/blastdb" Results

{
  echo "prepare_datasets.sh, $(date '+%Y-%m-%d %H:%M %Z'), $(uname -sm)"
  echo "cd-hit:      $(cd-hit -h 2>&1 | grep -m1 -i 'version' | sed 's/=//g;s/^[[:space:]]*//')"
  echo "blastp:      $(blastp -version | head -1)"
  echo "makeblastdb: $(makeblastdb -version | head -1)"
  echo "python:      $(python3 --version 2>&1)"
} > Results/tool_versions_prepare.txt
cat Results/tool_versions_prepare.txt

# 1. PDB chains at 90% identity -> 35 representatives
cd-hit -i "$R/kunitz_pdb_all.fasta" -o "$P/kunitz_pdb_nr90.fasta" -c 0.90 -n 5 > "$P/cdhit_pdb.log"

# 2. Candidate seeds: representatives of 45-80 residues with six cysteines -> 11 chains
python3 Scripts/select_seeds.py --nr90 "$P/kunitz_pdb_nr90.fasta" \
  --list "$P/seed_candidates_pdbefold.txt" --fasta "$P/seed_candidates.fasta"

# 3. PDBeFold run 1 (11 chains, Results/pdbefold/run1_*): 1D0D:A is a structural outlier and
#    is removed. PDBeFold run 2 (10 chains, Results/pdbefold/run2_*) gives the seed alignment.
python3 Scripts/select_seeds.py --nr90 "$P/kunitz_pdb_nr90.fasta" --exclude 1D0D_A \
  --list "$P/kunitz_seeds_pdbefold.txt" --fasta "$P/kunitz_seeds_nr90.fasta"
python3 Scripts/pdbefold_to_seeds.py --fasta Results/pdbefold/run2_10chains_fasta.seq \
  --ali "$P/kunitz_seeds_pdbefold.ali" --seqs "$P/kunitz_seeds.fasta"

# 4. Positives: all PF00014 entries (398) -> CD-HIT 90% -> 219 representatives
cat "$R/human_kunitz.fasta" "$R/nothuman_kunitz.fasta" > "$P/all_kunitz.fasta"
cd-hit -i "$P/all_kunitz.fasta" -o "$P/ok_kunitz.fasta" -c 0.90 -n 5 > "$P/cdhit_positives.log"

# 5. Remove positives with >= 95% identity to any of the 10 seed sequences.
#    The blast_results.txt in this repository was computed against eleven chains, the 10 seeds
#    and 5JB4:A. The awk filter keeps only hits to the 10 seeds; 5JB4:A has no hit above 77.8%
#    identity, so the result is the same as with the 10 seeds alone.
makeblastdb -in "$P/kunitz_seeds_nr90.fasta" -dbtype prot -out "$P/blastdb/kunitz_seeds" > /dev/null
blastp -query "$P/ok_kunitz.fasta" -db "$P/blastdb/kunitz_seeds" -outfmt 6 -evalue 1e-3 \
  -out "$P/blast_results.txt"
awk 'NR == FNR { if (/^>/) seed[substr($1, 2)] = 1; next } ($2 in seed) && $3 >= 95 { print $1 }' \
  "$P/kunitz_seeds_nr90.fasta" "$P/blast_results.txt" | sort -u > "$P/contaminated_ids.txt"

# 6. Folds by alternating records (211 positives: 106 + 105; 574,229 negatives: 287,115 + 287,114)
python3 Scripts/split_datasets.py --positives "$P/ok_kunitz.fasta" \
  --contaminated "$P/contaminated_ids.txt" --negatives "$R/swissprot_notkunitz.fasta" --outdir "$P"

echo "PDB representatives: $(grep -c '>' "$P/kunitz_pdb_nr90.fasta")"
echo "seed candidates:     $(grep -c '>' "$P/seed_candidates.fasta")"
echo "positives (CD-HIT):  $(grep -c '>' "$P/ok_kunitz.fasta")"
echo "seed-similar:        $(wc -l < "$P/contaminated_ids.txt")"
