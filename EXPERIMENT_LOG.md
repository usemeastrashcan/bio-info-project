# EXPERIMENT_LOG.md: lab notebook

Each entry: date, change, hypothesis, numbers before/after, decision.
Times are PKT (UTC+5).

---

## E0: Data verification (2026-12-09 15:56)
- **Change:** first run of `01_prepare_data.py`.
- **Result:** every fact in the brief matched exactly: 28,303 rows; partitions 5963/5451/5731/5696/5462;
  21,619 single-label; class counts identical; 52 sequences with non-standard residues (B, U, X); length 40–34,350;
  HPA 1,717 rows / 1,367 single-label / 5 under 30 aa / no non-standard residues. See `data/processed/data_facts_check.csv`.
- **Filtering:** DeepLoc 28,303 → **17,786** (6,684 multi-label, 3,799 other class, 34 non-standard residue, 0 too short).
  HPA 1,717 → **1,260** (350 multi-label, 104 other class, 3 too short). HPA: Nucleus 662, Cytoplasm 262,
  Mitochondrion 175, Cell membrane 161, Extracellular 0.
- **Exact duplicate sequences** within clean DeepLoc: 0.
- **Decision:** keep.

## E1: ESM-2 runtime and CPU oversubscription (2026-12-09 16:10)
- **Observation:** with ESM-2 and MMseqs2 running at the same time (each using 12 threads on 12 logical
  CPUs), the ESM-2 runtime projection for DeepLoc rose to ~300 min (log: "WARNING: projected runtime exceeds 90 min").
- **Hypothesis:** thread oversubscription (two 12-thread programs on 12 CPUs), not the model itself.
  Evidence: HPA (339k residues) took 2.9 min. DeepLoc has 26× the residues and ~35× the sum of squared
  lengths, which suggests ~60–100 min, not 300.
- **Action:** stopped ESM-2 (its 1000-protein chunks are kept, so it resumes) and let MMseqs2 finish first.
  ESM-2 will then be resumed alone and timed before deciding on truncation (1022 vs 512).
- **Decision:** pending (see E3).

## E2: Similarity-aware partitions contain hits above 30% identity (2026-12-09 16:20), surprise-rule check
- **Observation:** MMseqs2 (-s 7.5, -e 10) finds that, on average over the 5 partition splits, **56.9%** of test
  proteins have a best training hit above 30% `fident`, 9.0% above 50% and **1.2% above 90%** (max 1.000),
  even though DeepLoc 2.0 states that partitions share ≤30% identity. (Random splits: 79.4% / 43.7% / 12.6%.)
- **Investigation (evidence):**
  1. *Bug check.* Train/test ids are disjoint (asserted), every best hit is a training id (asserted),
     there are 0 identical sequences across train/test in any split, and the partition column was read
     correctly (sizes match the brief exactly).
  2. *Coverage.* MMseqs2 `fident` is identity over the aligned region only. For partition-split hits in the
     30–50% bin, median query coverage is 0.39; in the 50–90% bin, 0.26. These are mostly short local
     alignments (shared domains/motifs), not full-length homologs. For random splits the same bins have
     median coverage 0.66 and 0.98. DeepLoc's ≤30% criterion was computed differently (alignment-based
     identity over the full length), so the two numbers measure different things.
  3. *Isoforms.* Of the 208 partition-split test proteins with best identity >90%, **151 hit a splice isoform
     of the same UniProt entry** (e.g. test `O94762-2` vs train `O94762`, identity 1.0, qcov 1.0, tcov 0.41).
     The clean data has 188 accessions with several isoform entries; 68 of them are spread over more than one
     partition, and 95 of the 188 have isoforms with *different* labels.
- **Interpretation:** a real property of the public partitions, not a bug. Residual leakage in the
  similarity-aware split is small (≈1% of test proteins have a >90% hit, versus 12.6% in random splits), and
  the identity-bin analysis shows separately how these few proteins behave.
- **Decision:** keep the DeepLoc partitions exactly as published (fixed design decision) and report this
  honestly in the README/REPORT. No proteins are dropped.

## E3: ESM-2 runtime, measured alone (2026-12-09 16:38)
- **Change:** resumed ESM-2 after MMseqs2 finished (chunks 000–001 reused from the first run).
- **Result:** with the CPU to itself, the projection is stable at **~68–70 min** for DeepLoc (chunks 002–007:
  67 → 70 min). This confirms the E1 hypothesis: the ~300 min projection was caused by thread contention.
- **Decision:** keep truncation at **1022 residues** (below the 90-min limit, so no fallback to 512).
  Lesson: never run two all-core jobs at once; `run_all.sh` runs the steps one after another.

## E4: BASELINE, full pipeline run 1 (2026-12-09 18:35)
- **Settings:** config as committed (AAC+DPC untransformed; LogReg C ∈ {0.01, 0.1, 1, 10}; RF min_samples_leaf ∈ {1, 3};
  MMseqs2 -s 7.5). Step 4 took 49 min (≈5 min per split).
- **Leakage gap (random − similarity-aware), mean ± std over 5 splits each:**

| Model | Features | Accuracy random | Accuracy sim-aware | Gap acc | Gap macro-F1 | Gap MCC |
|---|---|---|---|---|---|---|
| Homology-NN | none | 0.774 ± 0.006 | 0.607 ± 0.017 | +0.167 ± 0.018 | +0.189 ± 0.025 | +0.221 ± 0.023 |
| LogReg | AAC+DPC | 0.579 ± 0.003 | 0.549 ± 0.012 | +0.030 ± 0.012 | +0.034 ± 0.012 | +0.039 ± 0.016 |
| RF | AAC+DPC | 0.646 ± 0.011 | 0.580 ± 0.025 | +0.066 ± 0.027 | +0.075 ± 0.024 | +0.088 ± 0.036 |
| LogReg | ESM-2 | 0.768 ± 0.012 | 0.751 ± 0.014 | +0.017 ± 0.018 | +0.019 ± 0.015 | +0.022 ± 0.024 |
| RF | ESM-2 | 0.776 ± 0.010 | 0.727 ± 0.016 | +0.049 ± 0.019 | +0.050 ± 0.017 | +0.064 ± 0.025 |

- **Acceptance review:**
  - all 10 splits × 5 model/feature combinations finished, no NaN ✔
  - gap table with std and bootstrap CI for all models and both feature sets ✔
  - Homology-NN random (0.774) ≫ similarity-aware (0.607) ✔
  - RF AAC+DPC similarity-aware macro-F1 0.566: well above the majority baseline (always "Nucleus":
    accuracy 0.307, macro-F1 ≈ 0.09) and below 0.9 ✔
  - identity-bin sizes reported, low-n flag implemented (no main-analysis bin has n < 30) ✔
  - HPA: not yet run (runs after the improvement loop is frozen, so it cannot influence any choice).
- **Anomaly check (surprise rule):** in the similarity-aware split, accuracy *drops* in the ≥90% bin (e.g.
  Homology-NN 0.724 in 50–90% → 0.641 in ≥90%). Investigated: 151 of the 209 proteins in that bin are isoforms whose best
  hit is another isoform of the same UniProt entry (E2). Homology-NN accuracy is **0.570 on these 151** versus
  **0.828 on the 58 non-isoform** high-identity proteins: isoforms of one gene are often annotated to *different*
  compartments, so copying the isoform's label fails. A real data property, not a bug. Kept.
- **Observations motivating improvements:** (a) LogReg on ESM-2 picked C = 0.01, the *lowest* grid value, in 5 of 10
  splits, so the optimum may lie below the grid. On AAC+DPC, C = 10 (the highest value) was chosen in 3 of 10. (b) AAC+DPC values are small, right-skewed fractions (most dipeptides
  ≈ 0.0025), for which a square-root transform often helps linear models. Trees are unaffected by monotone transforms.

## E5: Improvement round 1, LogReg C grid and square-root transform (2026-12-09 18:55)
- **Hypothesis:** (a) the best C lies outside the baseline grid {0.01, 0.1, 1, 10}; (b) a square-root transform of the
  skewed composition fractions helps the linear model.
- **Method (training data only):** `src/experiments/inner_cv_lr_options.py` repeats step 4's inner stratified 3-fold CV
  on the *training set* of each of the 10 splits, for C ∈ {0.001 … 100} and AAC+DPC with/without sqrt. No test or HPA
  data is touched. Output: `experiment_records/inner_cv_lr_options.csv` and `experiment_records/experiment_R1_R2_inner_cv.log`.
- **Result (mean inner-CV macro-F1 over 10 training sets):**

| Features | Transform | Baseline grid | Wide grid | Most-chosen C (wide) |
|---|---|---|---|---|
| AAC+DPC | none | 0.5707 | 0.5748 | 0.001 (8/10) |
| AAC+DPC | sqrt | 0.5724 | **0.5762** | 0.001 (7/10) |
| ESM-2 | none | 0.7780 | **0.7797** | 0.03 (9/10) |

- **Decision:** keep both. The gains are small (+0.002 to +0.006) but consistent, and they were chosen by the
  allowed rule (training-set inner CV). For AAC+DPC the best C (0.001) is again at the lower edge of the tested range,
  so the grid used in step 4 now goes down to 0.0001: `C_grid: [0.0001 … 10]`. Each split still picks its own C by
  inner CV. The sqrt transform is applied to **LogReg only** (`logreg_aac_dpc_transform: sqrt`). Random Forests split
  on the order of feature values, which a monotone transform does not change, so the RF runs are kept unchanged.
- **Baseline numbers saved** in `experiment_records/baseline_run1/` (with the baseline logs) for the before/after comparison.

### E5 result: before/after on the test splits (reported after the decision, not used for it)

| LogReg | Accuracy random | Accuracy sim-aware | Gap accuracy | Gap macro-F1 | Gap MCC |
|---|---|---|---|---|---|
| AAC+DPC **before** (C ∈ {0.01…10}, raw) | 0.579 ± 0.003 | 0.549 ± 0.012 | +0.030 ± 0.012 | +0.034 ± 0.012 | +0.039 ± 0.016 |
| AAC+DPC **after** (C ∈ {0.0001…10}, sqrt) | 0.579 ± 0.006 | 0.562 ± 0.018 | +0.017 ± 0.019 | +0.020 ± 0.015 | +0.023 ± 0.025 |
| ESM-2 **before** | 0.768 ± 0.012 | 0.751 ± 0.014 | +0.017 ± 0.018 | +0.019 ± 0.015 | +0.022 ± 0.024 |
| ESM-2 **after** | 0.769 ± 0.010 | 0.751 ± 0.016 | +0.018 ± 0.019 | +0.020 ± 0.017 | +0.024 ± 0.025 |

Chosen C after the change: AAC+DPC 0.001 or 0.003 in all 10 splits; ESM-2 0.03 (9/10) or 0.1 (1/10). These are interior
values, so the grid is wide enough. Interpretation: stronger regularisation makes the AAC+DPC model memorise less, which
raised its honest accuracy and shrank its gap. Random Forest and Homology-NN results are unchanged (not re-run).

## E6: Supplementary RF seeds on the partition splits (2026-12-09 18:45)
- **Change:** refit RF on each partition split with seeds 1–4, re-using the min_samples_leaf chosen for seed 0
  (`results/predictions_rf_seeds/`, summary `results/rf_partition_seed_variability.csv`).
- **Result:** mean similarity-aware accuracy over the 5 seeds: AAC+DPC 0.5779 ± 0.0015 (range 0.5762–0.5802);
  ESM-2 0.7271 ± 0.0005. The seed effect is ~15–30× smaller than the partition-to-partition std (0.025 / 0.016).
- **Decision:** keep seed 0 as the main result; the seed does not affect any conclusion.

## E7: HPA external check, surprise-rule investigation (2026-12-09 19:15)
- **Observation:** on HPA the AAC+DPC models score accuracy 0.33, *below* "always Nucleus" (0.525 on HPA), and RF AAC+DPC
  predicts "Extracellular" (a class HPA does not contain) for 497 of 1,260 proteins. ESM-2 models: 0.49–0.51. Homology-NN: 0.585.
- **Bug checks:** HPA feature rows are in the same order as `hpa_clean.csv` (asserted); Homology-NN, which uses the same
  ids and labels, scores 0.585, so labels and ids are correct; the HPA ESM-2 embeddings pass the same checks as DeepLoc.
- **Evidence for a dataset shift:**
  - HPA sequences are much shorter: median **174** residues (10th–90th percentile 66–604) vs **437** in DeepLoc.
    HPA hits >90% cover only a median 8% of the DeepLoc target (`tcov`), so many HPA sequences look like short isoforms/fragments.
  - In DeepLoc (partition test sets), **74% of proteins ≤100 residues are Extracellular**, and RF AAC+DPC predicts Extracellular
    for 91% of them. "Short → extracellular" is a real pattern *in DeepLoc*, and the model learned it.
  - The N-terminal hydrophobicity (a crude signal-peptide proxy) of HPA proteins predicted Extracellular is the same as the
    others (mean 0.369 vs 0.364), so the predictions are not driven by real secretion signals.
  - RF AAC+DPC accuracy by HPA length: ≤100 aa **0.057** (88% predicted Extracellular), 100–200: 0.303, 200–400: **0.517**,
    >400: **0.537**. The last two are close to its DeepLoc similarity-aware accuracy (0.58).
- **Action:** added a descriptive table `results/hpa_accuracy_by_length.csv` (config `hpa_length_bins`) to step 6. It is
  analysis only: no model was retrained, re-tuned or chosen using HPA (the predictions were loaded from the single
  earlier evaluation).
- **Decision:** report the HPA numbers as they are, together with the length-shift explanation.

## E8: Freeze (2026-12-09 19:20)
- After round 1 every acceptance criterion is met (E4) and no anomaly is unexplained (E2, E4, E7). Further rounds were
  considered and rejected: RF already picks min_samples_leaf = 1 (the lowest possible value); MMseqs2 "no hit" rates
  (3.9% random / 7.1% partitions) are low, so a more sensitive search is not needed (-s 7.5 is already near the maximum).
- **Frozen settings:** `config.yaml` as committed. **1 improvement round used (of max 3).**

## E9: Clean re-run proves reproducibility (2026-12-09)
- `bash run_all.sh --clean` deleted data/processed, results, figures and tmp, then rebuilt everything from the raw files.
- All 8 steps finished; 34/34 tests passed; total runtime about 3 h 2 min (ESM-2 86 min, models 68 min, MMseqs2 18 min).
- Comparison against a snapshot of the earlier results: **all 122 result CSVs identical** (same shapes, same text,
  maximum numeric difference 0). The pipeline is deterministic with the configured seeds.
