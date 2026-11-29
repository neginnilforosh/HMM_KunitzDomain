#!/usr/bin/env bash
# Control experiment (report Sections 2.10 and 3.7): does the alignment method matter when the
# seed set contains a structurally divergent chain?
#
# Both HMMs are rebuilt from the 11 chains of PDBeFold run 1 (the 10 seeds plus the tick
# anticoagulant peptide TAP, 1D0D:A, which run 1 flagged as a structural outlier) and evaluated
# exactly as the main models (Scripts/run_pipeline.sh). TAP itself (Swiss-Prot P17726) is removed
# from the evaluation because it is now a training sequence; phmmer lists every sequence of the
# folds that resembles the TAP chain.
#
# Requires: HMMER 3.4 (hmmbuild, hmmsearch, phmmer), MUSCLE 5, Python 3 with NumPy.
# Usage: bash Scripts/divergent_seed.sh        (from the repository root; CPU=4 by default)
set -euo pipefail
cd "$(dirname "$0")/.."
P=Data/Processed
D=$P/divergent_seed
R=Results/divergent_seed
W=${TMPDIR:-/tmp}/kunitz_divergent_seed
CPU=${CPU:-4}
mkdir -p "$D" "$R/hmmsearch" "$W"

# seed alignments and models
python3 Scripts/pdbefold_to_seeds.py --fasta Results/pdbefold/run1_11chains_fasta.seq \
  --ali "$D/seeds11_pdbefold.ali" --seqs "$D/seeds11.fasta"
muscle -align "$D/seeds11.fasta" -output "$D/seeds11_muscle5.afa" 2> "$R/hmmsearch/muscle.log"
hmmbuild -n structure_11 "$D/structure_11.hmm" "$D/seeds11_pdbefold.ali" > "$R/hmmsearch/hmmbuild_structure_11.log"
hmmbuild -n sequence_11 "$D/sequence_11.hmm" "$D/seeds11_muscle5.afa" > "$R/hmmsearch/hmmbuild_sequence_11.log"
python3 Scripts/alignment_agreement.py --structural "$D/seeds11_pdbefold.ali" \
  --sequence "$D/seeds11_muscle5.afa" --out "$R/alignment_agreement.json"

# evaluation sequences that resemble the new seed
awk '/^>1D0D:A/{p = 1; print; next} /^>/{p = 0} p' "$D/seeds11.fasta" > "$W/tap.fasta"
for k in 1 2; do
  phmmer --cpu "$CPU" --max -E 1e-3 --noali --tblout "$R/tap_similarity_fold$k.tbl" \
    "$W/tap.fasta" "$P/fold_$k.fasta" > /dev/null
done

# folds without TAP (P17726); positives unchanged
for k in 1 2; do
  ln -sf "$PWD/$P/pos_$k.fasta" "$W/pos_$k.fasta"
  awk '/^>/{keep = ($0 !~ /\|P17726\|/)} keep' "$P/fold_$k.fasta" > "$W/fold_$k.fasta"
done

# searches: identical options to the main models
for m in structure_11 sequence_11; do
  for k in 1 2; do
    hmmsearch --max --cpu "$CPU" --noali -E 10 \
      --tblout "$R/hmmsearch/${m}_fold$k.tbl" --domtblout "$R/hmmsearch/${m}_fold$k.domtbl" \
      "$D/$m.hmm" "$W/fold_$k.fasta" > /dev/null
  done
done

python3 Scripts/evaluate.py --processed "$W" --results "$R" --models structure_11 sequence_11 > /dev/null
python3 Scripts/divergent_seed_summary.py
