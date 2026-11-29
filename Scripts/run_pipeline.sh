#!/usr/bin/env bash
# HMM construction, consistency test, database searches, evaluation, Swiss-Prot scan and figures.
#
# Both HMMs are built from the same 10 seed chains and searched with identical settings.
# Each fold (positives + negatives) is searched as one database, so E-values are
# calibrated to the real size of the fold (no -Z).
#
# Needs HMMER 3.4, MUSCLE 5 and Python 3 with NumPy and Matplotlib.
# Run after Scripts/prepare_datasets.sh and Scripts/download_lineage.sh:  bash Scripts/run_pipeline.sh
set -euo pipefail
cd "$(dirname "$0")/.."
P=Data/Processed
R=Results
CPU=${CPU:-4}
mkdir -p "$R/hmmsearch" "$R/class" "$R/Figures" "$R/consistency" "$R/swissprot_scan"

{
  echo "run_pipeline.sh, $(date '+%Y-%m-%d %H:%M %Z'), $(uname -sm)"
  echo "hmmbuild:  $(hmmbuild -h | sed -n 2p | sed 's/^# //')"
  echo "hmmsearch: $(hmmsearch -h | sed -n 2p | sed 's/^# //')"
  echo "muscle:    $(muscle -version 2>&1 | head -1)"
  echo "python:    $(python3 --version 2>&1), numpy $(python3 -c 'import numpy; print(numpy.__version__)'), matplotlib $(python3 -c 'import matplotlib; print(matplotlib.__version__)')"
} > "$R/tool_versions_pipeline.txt"
cat "$R/tool_versions_pipeline.txt"

# 1. Structure-based HMM from the PDBeFold alignment of the 10 seed chains
hmmbuild -n structure_based "$P/structure_based.hmm" "$P/kunitz_seeds_pdbefold.ali" > "$R/hmmsearch/hmmbuild_structure_based.log"

# 2. Sequence-based HMM: MUSCLE 5 alignment of the same 10 sequences
muscle -align "$P/kunitz_seeds.fasta" -output "$P/seeds_muscle5.afa" 2> "$R/hmmsearch/muscle.log"
hmmbuild -n sequence_based "$P/sequence_based.hmm" "$P/seeds_muscle5.afa" > "$R/hmmsearch/hmmbuild_sequence_based.log"

# Residue heights for the HMM logo in Figure 2
hmmlogo --height_relent_abovebg "$P/structure_based.hmm" > "$R/structure_based_logo.txt"

# 3. Swiss-Prot without fragments (PF00014 entries + all other entries): the database of the
#    Swiss-Prot scan (step 8); its size is also used for the E-values of the consistency test
cat "$P/all_kunitz.fasta" "$P/swissprot_notkunitz_nofrag.fasta" > "$P/swissprot_nofrag.fasta"
Z=$(grep -c '>' "$P/swissprot_nofrag.fasta")

# 4. Consistency test: the 10 training sequences searched with each model
for model in structure_based sequence_based; do
  hmmsearch --max --noali -E 10 -Z "$Z" \
    --tblout "$R/consistency/${model}_seeds.tbl" --domtblout "$R/consistency/${model}_seeds.domtbl" \
    "$P/${model}.hmm" "$P/kunitz_seeds.fasta" > /dev/null
done

# 5. One database per fold (positives + negatives)
for k in 1 2; do
  cat "$P/pos_${k}.fasta" "$P/neg_${k}.fasta" > "$P/fold_${k}.fasta"
done

# 6. Searches: 2 models x 2 folds, identical options
for model in structure_based sequence_based; do
  for k in 1 2; do
    hmmsearch --max --cpu "$CPU" --noali -E 10 \
      --tblout "$R/hmmsearch/${model}_fold${k}.tbl" \
      --domtblout "$R/hmmsearch/${model}_fold${k}.domtbl" \
      "$P/${model}.hmm" "$P/fold_${k}.fasta" > /dev/null
  done
done

# 7. Evaluation: threshold sweep and 2-fold cross-validation; agreement of the two seed
#    alignments; InterPro check of the negatives
python3 Scripts/evaluate.py --processed "$P" --results "$R" --models structure_based sequence_based
python3 Scripts/alignment_agreement.py --structural "$P/kunitz_seeds_pdbefold.ali" \
  --sequence "$P/seeds_muscle5.afa" --out "$R/alignment_agreement.json"
python3 Scripts/interpro_check.py --interpro Data/Raw/uniprot/interpro_kunitz_without_PF00014.tsv \
  --results "$R" --out "$R/interpro_check.json"

# 8. Swiss-Prot scan: both models on the whole of Swiss-Prot (without fragments); hits at the final
#    threshold compared with the PF00014, InterPro and UniProt domain annotations, number of
#    domains per protein and taxonomic distribution; consistency test summary
for model in structure_based sequence_based; do
  hmmsearch --max --cpu "$CPU" --noali -E 10 \
    --tblout "$R/swissprot_scan/${model}.tbl" --domtblout "$R/swissprot_scan/${model}.domtbl" \
    "$P/${model}.hmm" "$P/swissprot_nofrag.fasta" > /dev/null
done
python3 Scripts/swissprot_scan.py --processed "$P" --results "$R" \
  --lineage Data/Raw/uniprot/kunitz_lineage.tsv --out "$R/swissprot_scan/summary.json"

# 9. Superposed seed structures and transforms (the structure panels of Figure 1 are rendered
#    from Results/superposition.json with Scripts/figure1_3dmol.html in a web browser)
python3 Scripts/superpose_seeds.py --ali "$P/kunitz_seeds_pdbefold.ali" \
  --pdb-dir Data/Raw/pdb_structures --outdir "$R/structures" --json "$R/superposition.json"

# 10. Figures 2-5, and Figure 1 when Results/Figures/panels/ holds the rendered panels
python3 Scripts/make_figures.py --processed "$P" --results "$R"
echo "Done. Results in $R/"
