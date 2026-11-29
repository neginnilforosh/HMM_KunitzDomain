# Profile HMMs for the Kunitz-type protease inhibitor domain (Pfam PF00014)

Project for *Laboratory of Bioinformatics 1* (MSc in Bioinformatics, University of Bologna).
A profile hidden Markov model (HMM) of the Kunitz/BPTI domain is built from structural information
and used to annotate the domain in UniProtKB/Swiss-Prot. To measure what the structural alignment
contributes, two HMMs are built from the same ten PDB chains and compared:

| Model | Training alignment | Training sequences |
|---|---|---|
| **Structure-based** | PDBeFold multiple structural alignment | 10 PDB chains |
| **Sequence-based** | MUSCLE 5.3 alignment of the same 10 sequences | the same 10 chains |

The report is [`Report/kunitz_report.pdf`](Report/kunitz_report.pdf).

## Main results

All sets come from Swiss-Prot release 2026_01 without fragments (565,361 complete sequences).

* **Consistency test.** Both models find all 10 training sequences (E ≤ 6.3 × 10⁻²¹).
* **Cross-validation.** 2-fold cross-validation of the E-value threshold (selected on one fold,
  applied to the other) on 197 positives and 564,993 negatives:

| Model | E-value | TP | FP | FN | MCC | TPR | PPV |
|---|---|---|---|---|---|---|---|
| Structure-based | full sequence | 194 | 4 | 3 | **0.9823** | 0.9848 | 0.9798 |
| Sequence-based | full sequence | 194 | 4 | 3 | **0.9823** | 0.9848 | 0.9798 |
| Structure-based | best domain | 193 | 3 | 4 | 0.9822 | 0.9797 | 0.9847 |
| Sequence-based | best domain | 193 | 3 | 4 | 0.9822 | 0.9797 | 0.9847 |

* The two models classify every sequence identically. MUSCLE reproduces 2,277 of the 2,295
  residue pairs that PDBeFold marks as structurally equivalent (99.2%). The 18 missing pairs all
  come from two residues of one chain (4U30:X).
* The thresholds selected on the two folds are 10⁻³ (fold 1) and 10⁻¹ (fold 2). Applied to fold 1,
  10⁻¹ admits the four false positives, all tick proteins that InterPro annotates as Kunitz domains
  (IPR036880) although they have no PF00014 cross-reference. Without the 10 such entries the MCC is
  0.9924 with no false positive. On both folds together the best threshold is 10⁻³ (MCC 0.9924).
* **Swiss-Prot scan.** At E ≤ 10⁻³ the structure-based model detects the domain in 364 of the 368
  PF00014 entries and in no other protein, with 437 domains (324 proteins with one domain; papilins
  with 11 and 12). The domain counts agree with the UniProt BPTI/Kunitz DOMAIN features for 356 of
  the 364 proteins. All 364 proteins are metazoan: Chordata 213 (snakes 146, mammals 62), Arthropoda
  84, Cnidaria 50, Mollusca 12, Nematoda 4, Annelida 1; two thirds come from venomous animals.
* **Control experiment.** With the structurally divergent tick anticoagulant peptide (TAP, 1D0D:A)
  added as an eleventh seed, MUSCLE reproduces only 92.2% of the structural residue pairs, and the
  structure-based model detects more of the divergent tick Kunitz proteins at E-values of 10⁻²–10⁻³
  (5 against 1 of 9 at 10⁻³). Under the PF00014 labels these detections count as false positives
  (`Scripts/divergent_seed.sh`, `Results/divergent_seed/`).

## Workflow

1. **Seed chains.** PDB search (Pfam PF00014, resolution ≤ 3.5 Å, polymer entity length 45–80
   residues): 135 entries, 390 chains → CD-HIT 90% → 35 representatives →
   `select_seeds.py` (45–80 residues, six cysteines) → 11 candidates.
2. **Structural alignment (PDBeFold, web service).** Run 1 with the 11 candidates: 1D0D:A is a
   structural outlier (consensus RMSD 2.71 Å; all others 0.49–0.95 Å) and is removed. Run 2 with
   the remaining 10 chains: 51 equivalent residues per chain, RMSD 0.73 Å. Both runs are saved in
   `Results/pdbefold/`.
3. **HMMs and consistency test.** `hmmbuild` on the PDBeFold alignment and on the MUSCLE alignment;
   the 10 training sequences searched with both models.
4. **Datasets.** Swiss-Prot 2026_01; fragments removed first (30 of the 398 PF00014 entries, 9,236 of
   the 574,229 other entries). Positives: 368 PF00014 entries → CD-HIT 90% → 205 → 8 removed
   (≥ 95% identity to a seed, BLASTp) → 197. Negatives: the 564,993 entries without PF00014. Two
   folds by alternating records (99 + 98 positives, 282,497 + 282,496 negatives).
5. **Searches.** `hmmsearch --max --noali -E 10` on each fold (positives + negatives, no `-Z`).
6. **Evaluation.** Thresholds 10⁻¹ … 10⁻¹² (maximum MCC, ties to the stricter one), 2-fold
   cross-validation, full-sequence and best-domain E-values; InterPro label check.
7. **Swiss-Prot scan.** Both models on all 565,361 complete Swiss-Prot sequences at the final
   threshold 10⁻³; comparison with PF00014, InterPro and the UniProt DOMAIN features; domains per
   protein (i-Evalue ≤ 10⁻³); taxonomic distribution from the UniProt lineages.
8. **Divergent-seed experiment.** Both HMMs rebuilt from the 11 chains of PDBeFold run 1 (10 seeds +
   TAP); TAP itself (P17726) removed from the evaluation; same searches and cross-validation, plus a
   comparison at fixed thresholds.

## Repository structure

```
Data/
  Raw/        pdb_ids.txt, kunitz_pdb_all.fasta            PDB search (135 entries, 390 chains)
              human_kunitz.fasta, nothuman_kunitz.fasta     PF00014 entries (18 + 380, with fragments)
              swissprot_notkunitz.fasta                     other entries (not in git, see below)
              pdb_structures/                               coordinate files of the 11 candidates
              uniprot/                                      InterPro query result, lineages and DOMAIN
                                                            features (kunitz_lineage.tsv), with READMEs
  Processed/  kunitz_pdb_nr90.fasta(.clstr)                 35 PDB representatives
              seed_candidates_pdbefold.txt, seed_candidates.fasta  11 candidates (PDBeFold run 1 input)
              kunitz_seeds_pdbefold.txt, kunitz_seeds_nr90.fasta  10 seeds (PDBeFold run 2 input)
              kunitz_seeds_pdbefold.ali                     structural seed alignment (80 columns)
              kunitz_seeds.fasta                            the 10 seed sequences
              seeds_muscle5.afa                             MUSCLE alignment (79 columns)
              structure_based.hmm, sequence_based.hmm       the two HMMs
              all_kunitz.fasta, ok_kunitz.fasta(.clstr)     PF00014 without fragments / after CD-HIT
              blast_results.txt, contaminated_ids.txt       seed-similarity filter
              ok_kunitz_clean.fasta, pos_1.fasta, pos_2.fasta
              divergent_seed/                               11-seed alignments and HMMs (with TAP)
Scripts/
  prepare_datasets.sh      fragment removal, CD-HIT, seed selection, BLASTp filter, folds
  download_lineage.sh      UniProt lineages and DOMAIN features for the Swiss-Prot scan
  select_seeds.py          candidate seeds (length and cysteine filter)
  pdbefold_to_seeds.py     PDBeFold FASTA -> seed alignment and seed sequences
  split_datasets.py        removes seed-similar positives; alternating-record folds
  run_pipeline.sh          HMMs, consistency test, searches, evaluation, InterPro check, Swiss-Prot scan, figures
  evaluate.py              .class files, threshold sweep, cross-validation
  swissprot_scan.py        consistency test summary; Swiss-Prot scan (annotations, domains, taxonomy)
  alignment_agreement.py   PDBeFold vs MUSCLE residue-pair agreement
  interpro_check.py        relabelling / exclusion of InterPro-annotated negatives
  divergent_seed.sh        control experiment with TAP as an eleventh seed
  divergent_seed_summary.py  comparison of the 10- and 11-seed models at fixed thresholds
  superpose_seeds.py       superposition of the seeds on 1T8L:B and its transforms (Figure 1)
  figure1_3dmol.html       3Dmol.js rendering of the structure panels (Figure 1), runs in a browser
  make_figures.py          Figures 1-5
  report_tables.py         tables of the report generated from the results
  performance.py           confusion matrix and metrics at one threshold
Results/
  dataset_counts.txt       sizes of every set (written by prepare_datasets.sh)
  pdbefold/                PDBeFold runs 1 and 2 (alignments, scores)
  consistency/             the 10 training sequences searched with each model
  hmmsearch/               tblout / domtblout files, hmmbuild and MUSCLE logs
  evaluation.json          all metrics; threshold_sweep.tsv: every threshold, fold and model
  swissprot_scan/          searches of the whole of Swiss-Prot; summary.json
  alignment_agreement.json, interpro_check.json, superposition.json
  structures/              superposed seed domains (PDB format)
  divergent_seed/          control experiment: searches, evaluation, summary.json, threshold_comparison.tsv
  Figures/                 Figures 1-5 (PDF and PNG); panels/: the 3Dmol.js rendering of Figure 1
  tool_versions_*.txt      versions of every program used
Report/
  kunitz_report.tex / .pdf, references.tex, generated/ (tables written by report_tables.py)
```

## Reproducing

```bash
conda env create -f environment.yml
conda activate hmm-kunitz
bash Scripts/prepare_datasets.sh   # fragments, CD-HIT, BLAST+, folds
bash Scripts/download_lineage.sh   # UniProt lineages and DOMAIN features (network)
bash Scripts/run_pipeline.sh       # HMMER, MUSCLE, evaluation, Swiss-Prot scan, figures
bash Scripts/divergent_seed.sh     # control experiment (Sections 2.10 and 3.7)
# Figure 1 panels: open Scripts/figure1_3dmol.html in a browser, choose Results/superposition.json,
# Render, Save PNG, and move figure1_panels_3dmol.png and the printed label positions
# (fig1_labels.json) to Results/Figures/panels/
python3 Scripts/make_figures.py && python3 Scripts/report_tables.py
cd Report && pdflatex kunitz_report.tex && pdflatex kunitz_report.tex
```

`Data/Raw/swissprot_notkunitz.fasta` (about 290 MB) and the files derived from it are larger than
GitHub allows and are not tracked. Download it from UniProt (release 2026_01, query
`(reviewed:true) NOT (xref:pfam-PF00014)`, FASTA) and save it under that name; the other queries are
listed at the top of `Scripts/prepare_datasets.sh`. Fragments are removed by the script (entries
whose FASTA description carries `(Fragment)` or `(Fragments)`, i.e. those excluded by the query term
`AND (fragment:false)`).

PDBeFold (https://www.ebi.ac.uk/msd-srv/ssm/) is a web service: multiple alignment, source
"List of PDB codes", default settings, with `Data/Processed/seed_candidates_pdbefold.txt`
(run 1) or `Data/Processed/kunitz_seeds_pdbefold.txt` (run 2). Upper-case residues in its FASTA
output are the structurally equivalent positions.
