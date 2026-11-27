# Profile HMMs for the Kunitz-type protease inhibitor domain (Pfam PF00014)

Project for *Laboratory of Bioinformatics 1* (MSc in Bioinformatics, University of Bologna).
Two profile hidden Markov models (HMMs) of the Kunitz/BPTI domain are built from the same ten
PDB chains and compared on UniProtKB/Swiss-Prot:

| Model | Training alignment | Training sequences |
|---|---|---|
| **Structure-based** | PDBeFold multiple structural alignment | 10 PDB chains |
| **Sequence-based** | MUSCLE 5.3 alignment of the same 10 sequences | the same 10 chains |

The report is [`Report/kunitz_report.pdf`](Report/kunitz_report.pdf).

## Main results

Pooled 2-fold cross-validation: the E-value threshold is selected on one fold and applied to the
other. The evaluation set has 211 positives and 574,229 negatives.

| Model | E-value | TP | FP | FN | MCC | TPR | PPV |
|---|---|---|---|---|---|---|---|
| Structure-based | full sequence | 208 | 1 | 3 | **0.9905** | 0.9858 | 0.9952 |
| Sequence-based | full sequence | 208 | 1 | 3 | **0.9905** | 0.9858 | 0.9952 |
| Structure-based | best domain | 207 | 1 | 4 | 0.9881 | 0.9810 | 0.9952 |
| Sequence-based | best domain | 207 | 1 | 4 | 0.9881 | 0.9810 | 0.9952 |

* The two models classify every sequence identically. MUSCLE reproduces 2,277 of the 2,295
  residue pairs that PDBeFold marks as structurally equivalent (99.2%). The 18 missing pairs all
  come from two residues of one chain (4U30:X).
* The only false positive, RsTIQ7 (P84555), is one of 12 tick proteins in the negative set that
  InterPro annotates as Kunitz domains (IPR036880) although they have no PF00014
  cross-reference. Without these 12 entries the MCC is 0.9929 with no false positive.

* **Control experiment.** With the structurally divergent tick anticoagulant peptide (TAP, 1D0D:A)
  added as an eleventh seed, MUSCLE reproduces only 92.2% of the structural residue pairs, and the
  structure-based model detects more of the divergent tick Kunitz proteins at E-values of 10⁻²–10⁻³
  (6 against 1 of 11 at 10⁻³). Under the PF00014 labels these detections count as false positives
  (`Scripts/divergent_seed.sh`, `Results/divergent_seed/`).

## Workflow

1. **Seed chains.** PDB search (Pfam PF00014, resolution ≤ 3.5 Å, polymer entity length 45–80
   residues): 135 entries, 390 chains → CD-HIT 90% → 35 representatives →
   `select_seeds.py` (45–80 residues, six cysteines) → 11 candidates.
2. **Structural alignment (PDBeFold, web service).** Run 1 with the 11 candidates: 1D0D:A is a
   structural outlier (consensus RMSD 2.71 Å; all others 0.49–0.95 Å) and is removed. Run 2 with
   the remaining 10 chains: 51 equivalent residues per chain, RMSD 0.73 Å. Both runs are saved in
   `Results/pdbefold/`.
3. **Datasets.** Swiss-Prot 2026_01. Positives: 398 PF00014 entries → CD-HIT 90% → 219 →
   8 removed (≥ 95% identity to a seed, BLASTp) → 211. Negatives: the 574,229 entries without
   PF00014. Two folds by alternating records (106 + 105 positives, 287,115 + 287,114 negatives).
4. **HMMs and searches.** `hmmbuild` on the PDBeFold alignment and on the MUSCLE alignment;
   `hmmsearch --max --noali -E 10` on each fold (positives + negatives, no `-Z`).
5. **Evaluation.** Thresholds 10⁻¹ … 10⁻¹² (maximum MCC, ties to the stricter one), 2-fold
   cross-validation, full-sequence and best-domain E-values; InterPro label check.
6. **Divergent-seed experiment.** Both HMMs rebuilt from the 11 chains of PDBeFold run 1 (10 seeds +
   TAP); TAP itself (P17726) removed from the evaluation; same searches and cross-validation, plus a
   comparison at fixed thresholds.

## Repository structure

```
Data/
  Raw/        pdb_ids.txt, kunitz_pdb_all.fasta            PDB search (135 entries, 390 chains)
              human_kunitz.fasta, nothuman_kunitz.fasta     PF00014 entries (18 + 380)
              swissprot_notkunitz.fasta                     negatives (not in git, see below)
              pdb_structures/                               coordinate files of the 11 candidates
              uniprot/                                      InterPro query result (README.txt)
  Processed/  kunitz_pdb_nr90.fasta(.clstr)                 35 PDB representatives
              seed_candidates_pdbefold.txt, seed_candidates.fasta  11 candidates (PDBeFold run 1 input)
              kunitz_seeds_pdbefold.txt, kunitz_seeds_nr90.fasta  10 seeds (PDBeFold run 2 input)
              kunitz_seeds_pdbefold.ali                     structural seed alignment (80 columns)
              kunitz_seeds.fasta                            the 10 seed sequences
              seeds_muscle5.afa                             MUSCLE alignment (79 columns)
              structure_based.hmm, sequence_based.hmm       the two HMMs
              all_kunitz.fasta, ok_kunitz.fasta(.clstr)     positives before / after CD-HIT
              blast_results.txt, contaminated_ids.txt       seed-similarity filter
              ok_kunitz_clean.fasta, pos_1.fasta, pos_2.fasta
              divergent_seed/                               11-seed alignments and HMMs (with TAP)
Scripts/
  prepare_datasets.sh      CD-HIT, seed selection, BLASTp filter, folds
  select_seeds.py          candidate seeds (length and cysteine filter)
  pdbefold_to_seeds.py     PDBeFold FASTA -> seed alignment and seed sequences
  split_datasets.py        removes seed-similar positives; alternating-record folds
  run_pipeline.sh          HMMs, searches, evaluation, InterPro check, figures
  evaluate.py              .class files, threshold sweep, cross-validation
  alignment_agreement.py   PDBeFold vs MUSCLE residue-pair agreement
  interpro_check.py        relabelling / exclusion of InterPro-annotated negatives
  divergent_seed.sh        control experiment with TAP as an eleventh seed
  divergent_seed_summary.py  comparison of the 10- and 11-seed models at fixed thresholds
  superpose_seeds.py       superposition of the seeds on 1T8L:B and its transforms (Figure 1)
  figure1_3dmol.html       3Dmol.js rendering of the structure panels (Figure 1), runs in a browser
  make_figures.py          Figures 1-4
  report_tables.py         tables of the report generated from the results
  performance.py           confusion matrix and metrics at one threshold
Results/
  pdbefold/                PDBeFold runs 1 and 2 (alignments, scores)
  hmmsearch/               tblout / domtblout files, hmmbuild and MUSCLE logs
  evaluation.json          all metrics; threshold_sweep.tsv: every threshold, fold and model
  alignment_agreement.json, interpro_check.json, superposition.json
  structures/              superposed seed domains (PDB format)
  divergent_seed/          control experiment: searches, evaluation, summary.json, threshold_comparison.tsv
  Figures/                 Figures 1-4 (PDF and PNG); panels/: the 3Dmol.js rendering of Figure 1
  tool_versions_*.txt      versions of every program used
Report/
  kunitz_report.tex / .pdf, references.tex, generated/ (tables written by report_tables.py)
```

## Reproducing

```bash
conda env create -f environment.yml
conda activate hmm-kunitz
bash Scripts/prepare_datasets.sh   # CD-HIT, BLAST+, folds
bash Scripts/run_pipeline.sh       # HMMER, MUSCLE, evaluation, figures
bash Scripts/divergent_seed.sh     # control experiment (Sections 2.8 and 3.6)
# Figure 1 panels: open Scripts/figure1_3dmol.html in a browser, choose Results/superposition.json,
# Render, Save PNG, and move figure1_panels_3dmol.png and the printed label positions
# (fig1_labels.json) to Results/Figures/panels/
python3 Scripts/make_figures.py && python3 Scripts/report_tables.py
cd Report && pdflatex kunitz_report.tex && pdflatex kunitz_report.tex
```

`Data/Raw/swissprot_notkunitz.fasta` (about 290 MB) and the negative folds are larger than GitHub
allows and are not tracked. Download the negatives from UniProt (release 2026_01, query
`(reviewed:true) NOT (xref:pfam-PF00014)`, FASTA) and save them under that name; the other
queries are listed at the top of `Scripts/prepare_datasets.sh`.

PDBeFold (https://www.ebi.ac.uk/msd-srv/ssm/) is a web service: multiple alignment, source
"List of PDB codes", default settings, with `Data/Processed/seed_candidates_pdbefold.txt`
(run 1) or `Data/Processed/kunitz_seeds_pdbefold.txt` (run 2). Upper-case residues in its FASTA
output are the structurally equivalent positions.
