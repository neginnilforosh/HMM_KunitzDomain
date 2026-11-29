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
#   pdb_structures/           coordinate files of the 11 seed candidates (Figure 1).
#   human_kunitz.fasta        UniProtKB, release 2026_01: (reviewed:true) AND (xref:pfam-PF00014) AND (organism_id:9606)  -> 18
#   nothuman_kunitz.fasta     (reviewed:true) AND (xref:pfam-PF00014) NOT (organism_id:9606)                             -> 380
#   swissprot_notkunitz.fasta (reviewed:true) NOT (xref:pfam-PF00014)                                                  -> 574,229
#   (398 + 574,229 = 574,627 entries, the whole release.)
#
# Fragments. Only complete, manually curated sequences are used. Entries that UniProt flags as
# fragments (FASTA description ending in "(Fragment)" or "(Fragments)", the entries excluded by the
# query term "AND (fragment:false)") are removed in step 4, before any other processing:
# 30 of the 398 PF00014 entries and 9,236 of the 574,229 other entries.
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

# 4. Remove fragments.
#    all_kunitz.fasta: the PF00014 entries without fragments (368)
#    swissprot_notkunitz_nofrag.fasta: the other Swiss-Prot entries without fragments (564,993)
nofrag() { awk '/^>/ { keep = ($0 !~ /\(Fragments?\)/) } keep' "$@"; }
nofrag "$R/human_kunitz.fasta" "$R/nothuman_kunitz.fasta" > "$P/all_kunitz.fasta"
nofrag "$R/swissprot_notkunitz.fasta" > "$P/swissprot_notkunitz_nofrag.fasta"

# 5. Positives: PF00014 entries without fragments -> CD-HIT 90% -> representatives
cd-hit -i "$P/all_kunitz.fasta" -o "$P/ok_kunitz.fasta" -c 0.90 -n 5 > "$P/cdhit_positives.log"

# 6. Remove positives with >= 95% identity to any of the 10 seed sequences (BLASTp, E <= 1e-3)
makeblastdb -in "$P/kunitz_seeds_nr90.fasta" -dbtype prot -out "$P/blastdb/kunitz_seeds" > /dev/null
blastp -query "$P/ok_kunitz.fasta" -db "$P/blastdb/kunitz_seeds" -outfmt 6 -evalue 1e-3 \
  -out "$P/blast_results.txt"
awk '$3 >= 95 { print $1 }' "$P/blast_results.txt" | sort -u > "$P/contaminated_ids.txt"

# 7. Folds by alternating records
python3 Scripts/split_datasets.py --positives "$P/ok_kunitz.fasta" \
  --contaminated "$P/contaminated_ids.txt" --negatives "$P/swissprot_notkunitz_nofrag.fasta" --outdir "$P"

{
  echo "PDB representatives:          $(grep -c '>' "$P/kunitz_pdb_nr90.fasta")"
  echo "seed candidates:              $(grep -c '>' "$P/seed_candidates.fasta")"
  echo "PF00014 entries:              $(cat "$R/human_kunitz.fasta" "$R/nothuman_kunitz.fasta" | grep -c '>')"
  echo "PF00014 without fragments:    $(grep -c '>' "$P/all_kunitz.fasta")"
  echo "positives after CD-HIT 90%:   $(grep -c '>' "$P/ok_kunitz.fasta")"
  echo "seed-similar positives:       $(wc -l < "$P/contaminated_ids.txt")"
  echo "positives, fold 1 / fold 2:   $(grep -c '>' "$P/pos_1.fasta") / $(grep -c '>' "$P/pos_2.fasta")"
  echo "other entries:                $(grep -c '>' "$R/swissprot_notkunitz.fasta")"
  echo "other entries, no fragments:  $(grep -c '>' "$P/swissprot_notkunitz_nofrag.fasta")"
  echo "negatives, fold 1 / fold 2:   $(grep -c '>' "$P/neg_1.fasta") / $(grep -c '>' "$P/neg_2.fasta")"
} | tee Results/dataset_counts.txt
