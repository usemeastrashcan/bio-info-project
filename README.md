# How much does sequence similarity inflate subcellular localisation accuracy?

*BCS 7A Bioinformatics project: measuring homology leakage on DeepLoc 2.0.*

## What this project measures, and why it matters

Machine-learning models that predict where a protein lives in the cell (nucleus, mitochondrion, …) are often
tested on a **random** train/test split. Proteins come in families of similar sequences (homologs), so a random
split usually puts a close relative of almost every test protein into the training set. A model can then score
well simply by "remembering" that relative, without learning the general rules of localisation. This is called
**homology leakage**. It makes reported accuracy look better than what the model achieves on genuinely new
proteins, which is how such tools are used in practice. This project measures **how big that inflation is**:
the same models are evaluated on a random split and on a **similarity-aware** split (the DeepLoc 2.0
partitions), and the **leakage gap** (random score minus similarity-aware score) is reported.
A **homology nearest-neighbour** baseline, which only copies the label of the most similar training protein,
shows how much accuracy similarity alone can buy.

The main findings are in [REPORT.md](REPORT.md). Design choices and deviations are in [DECISIONS.md](DECISIONS.md),
and the lab notebook (every experiment, before/after numbers) is in [EXPERIMENT_LOG.md](EXPERIMENT_LOG.md).

## How to run

Requirements: Linux or macOS (on Windows use WSL2; MMseqs2 from bioconda does not run natively on Windows),
about 6 GB free disk space, internet access for the first run (data, packages, ESM-2 weights). No GPU needed.

```bash
# 1. Install conda if you don't have it (Miniforge):
#    https://github.com/conda-forge/miniforge  ->  bash Miniforge3-$(uname)-$(uname -m).sh
# 2. Create the environment (≈5 min)
conda env create -f environment.yml          # or: mamba env create -f environment.yml
conda activate homology-leakage
# 3. Run everything (downloads data, runs all steps and the tests)
bash run_all.sh            # resumes if interrupted; finished work is skipped
bash run_all.sh --clean    # full re-run from scratch (raw data kept)
# (or: make all / make clean-run)
```

**Expected runtime** on a CPU-only laptop (Intel i5-1235U, 12 threads, 16 GB RAM): see the table at the end of
this file (about 3 hours in total on a 12-thread CPU; ESM-2 embeddings and the Random Forests take most of it).
Long steps print progress to `logs/<step>.log`. Run `tail -f logs/04_splits_and_models.log` to follow along.

## Pipeline steps

All paths and parameters come from [`config.yaml`](config.yaml). Every step prints a short summary.

| Step | Script / command | Input | Output |
|---|---|---|---|
| 0 | `python src/00_download_data.py` | URLs in config | `data/raw/*.csv`, `data/raw/CHECKSUMS.txt` (size + SHA256 verified) |
| 1 | `python src/01_prepare_data.py` | raw CSVs | `data/processed/{deeploc,hpa}_clean.csv`, `*.fasta`, `removal_log.csv`, `removal_summary.csv`, `data_facts_check.csv`, `figures/class_distribution_*.png` |
| 2 | `python src/02_features.py` | clean CSVs | `features_aac_dpc_{deeploc,hpa}.parquet` (420 features), `esm2_8M_{deeploc,hpa}.npy` + `_ids.txt` (320-dim) |
| 3 | `python src/03_mmseqs_identity.py` | clean DeepLoc | `data/processed/splits/*.txt` (10 splits), `results/identity_<split>.csv`, `identity_summary.csv`, `exact_duplicates.csv` |
| 4 | `python src/04_splits_and_models.py` | features, splits, identity | `results/predictions/<split>_<model>_<features>.csv`, `results/hyperparams/*.json`, `results/fit_audit/*.json`, supplementary `results/predictions_rf_seeds/` |
| 5 | `python src/05_metrics_and_plots.py` | predictions | `leakage_gap_table.csv`, `metrics_per_split.csv`, `per_compartment_f1.csv`, `per_class_precision_recall.csv`, `identity_bin_accuracy.csv`, all figures |
| 6 | `python src/06_hpa_eval.py` | everything above + HPA | `hpa_results.csv`, `hpa_per_class.csv`, `identity_hpa.csv`, `hpa_identity_summary.csv`, `hpa_identity_bin_accuracy.csv`, `hpa_accuracy_by_length.csv` |
| 7 | `python src/07_tool_demo.py` | clean DeepLoc | `results/tool_demo/`, `tool_demo_summary.csv`, `figures/tool_demo_identity.png` |
| T | `python -m pytest -q tests/` | all outputs | sanity tests (must pass) |
| (exp.) | `python src/experiments/inner_cv_lr_options.py` | training sets only | improvement-round evidence in `experiment_records/` (not part of `run_all.sh`; already run once) |

### What happens in each step (plain English)

1. **Data.** Keep proteins with exactly one location label among the five largest classes (Nucleus, Cytoplasm,
   Extracellular, Cell membrane, Mitochondrion). Remove sequences under 30 residues or with letters other than
   the 20 standard amino acids. Every removed protein is listed with its reason in `removal_log.csv`.
   HPA (external test set) gets the same filter. It has **no Extracellular proteins**, so HPA is scored on 4 classes.
2. **Features.** *AAC+DPC*: the fraction of each amino acid (20 numbers) and of each pair of neighbouring amino
   acids (400 numbers). *ESM-2*: a small protein language model (8 million parameters) reads the sequence. We
   average its last-layer vectors over the residues (320 numbers). **Proteins longer than 1022 residues are
   truncated to their first 1022 residues for ESM-2** (2,104 of 17,786 DeepLoc proteins).
3. **Splits and identity.** *Random*: 80/20, stratified by class, seeds 0–4. *Similarity-aware*: train on 4
   DeepLoc partitions, test on the 5th, rotated over all 5. For every split, each test protein is searched against
   the training proteins with MMseqs2, and its best hit's identity is stored.
4. **Models.** Logistic Regression and Random Forest on each feature set, with hyperparameters chosen by 3-fold
   CV **inside the training set only**. Plus the Homology-NN baseline (copy the label of the best MMseqs2 hit).
5. **Metrics.** Accuracy, macro-F1 and MCC per split, then mean ± std over the 5 splits of each type. The gap is
   random minus similarity-aware. Accuracy is also broken down by identity bin.
6. **HPA.** Final models are trained once on all clean DeepLoc data and evaluated once on HPA (no tuning).
7. **Tool demo.** The reusable split tool is run on DeepLoc and compared with random/partition splits.

### Exact MMseqs2 commands

Identity search (steps 3 and 6; one run per split, with a freshly emptied `tmp/mmseqs`):

```bash
mmseqs easy-search test.fasta train.fasta hits.tsv tmp/mmseqs \
  --format-output "query,target,fident,alnlen,evalue,bits,qcov,tcov" \
  -s 7.5 -e 10 --max-seqs 1000 --threads 12
```

The **best hit** of a test protein is the hit with the highest bit score (ties: higher `fident`). Test proteins
with no hit get identity NaN and `no_hit=True`. Every command actually run is logged in `logs/mmseqs_commands.log`.

Clustering in the split tool:

```bash
mmseqs easy-cluster all.fasta clu tmp --min-seq-id 0.3 -c 0.8 --cov-mode 0 --threads 12
```

## The leakage-free split tool

`src/make_leakage_free_split.py` makes a similarity-aware split for **any** labelled protein FASTA:

```bash
# labels in the header (">P12345|Nucleus") ...
python src/make_leakage_free_split.py --fasta my_proteins.fasta --outdir my_split
# ... or in a CSV with columns id,label
python src/make_leakage_free_split.py --fasta data/processed/deeploc.fasta \
    --labels data/processed/deeploc_clean.csv --max-identity 0.3 --test-fraction 0.2 --seed 0 \
    --outdir results/tool_demo
```

It clusters the proteins (MMseqs2, identity ≥ `--max-identity` over ≥ 80% coverage) and assigns *whole clusters*
to train or test, greedily keeping each class at the requested test fraction. It writes `train.fasta`, `test.fasta`,
`assignment.csv`, `clusters.tsv`, and a `report.md`/`report.json` with sizes, class counts and an honest verification
(MMseqs2 search of test vs train: maximum and distribution of the remaining identity).

## Results and output files

### Results in one table

Leakage gap = random-split score − similarity-aware score (mean ± std over 5 splits each; full table in
`results/leakage_gap_table.csv`, explanation in [REPORT.md](REPORT.md)):

| Model | Features | Accuracy random | Accuracy sim-aware | Gap accuracy | Gap macro-F1 | Gap MCC |
|---|---|---|---|---|---|---|
| Homology-NN | none (MMseqs2) | 0.774 ± 0.006 | 0.607 ± 0.017 | +0.167 ± 0.018 | +0.189 ± 0.025 | +0.221 ± 0.023 |
| Random Forest | AAC+DPC | 0.646 ± 0.011 | 0.580 ± 0.025 | +0.066 ± 0.027 | +0.075 ± 0.024 | +0.088 ± 0.036 |
| Logistic Reg. | AAC+DPC | 0.579 ± 0.006 | 0.562 ± 0.018 | +0.017 ± 0.019 | +0.020 ± 0.015 | +0.023 ± 0.025 |
| Random Forest | ESM-2 | 0.776 ± 0.010 | 0.727 ± 0.016 | +0.049 ± 0.019 | +0.050 ± 0.017 | +0.064 ± 0.025 |
| Logistic Reg. | ESM-2 | 0.769 ± 0.010 | 0.751 ± 0.016 | +0.018 ± 0.019 | +0.020 ± 0.017 | +0.024 ± 0.025 |

**How to read the leakage gap.** A gap near 0 means the model does as well on proteins *without* close relatives in
the training set as on a random test set, so its random-split score can be trusted. A large positive gap means part of
the random-split score came from recognising close relatives, so the score overstates real-world performance. The
`± std` is the spread over splits (√(var_random + var_simaware)). The `gap_ci95_low/high` columns give a bootstrap 95%
interval over test proteins. If the interval excludes 0, the gap is not just test-set noise.

### Output files

| File | What it contains / how to read it |
|---|---|
| `results/leakage_gap_table.csv` | **Main result.** Per model × feature set × metric: random mean/std, similarity-aware mean/std, gap, gap_std, relative gap (%), bootstrap 95% CI |
| `results/metrics_per_split.csv` | accuracy, macro-F1, MCC and per-class F1/precision/recall for every one of the 10 splits |
| `results/per_compartment_f1.csv` | per-class F1, mean ± std per split type; `per_class_precision_recall.csv` is the supplementary precision/recall table |
| `results/identity_<split>.csv` | best MMseqs2 training hit of each test protein (identity `fident` 0–1 and %, bits, E-value, coverage, `no_hit`) |
| `results/identity_summary.csv` | per split: mean/median/percentiles/max identity and fraction of test proteins above 30/50/90% |
| `results/exact_duplicates.csv` | test proteins with an identical sequence in training (0 in all splits) |
| `results/identity_bin_accuracy.csv` | accuracy (and macro-F1 if n ≥ 30) per identity bin, pooled over the 5 splits of each type; `low_n=True` flags bins with < 30 proteins |
| `results/hpa_results.csv` | external HPA check: accuracy, macro-F1 over the 4 classes present, MCC, number of (wrong) "Extracellular" predictions |
| `results/hpa_per_class.csv`, `hpa_identity_summary.csv`, `identity_hpa.csv`, `hpa_identity_bin_accuracy.csv`, `hpa_accuracy_by_length.csv` | HPA details: per-class scores, identity to DeepLoc, accuracy by identity and by sequence length |
| `results/rf_partition_seed_variability.csv` | supplementary: RF similarity-aware scores for 5 different random seeds |
| `results/predictions/*.csv` | every prediction: id, true label, predicted label, best identity |
| `results/hyperparams/*.json` | the hyperparameters chosen by inner CV for every model and split |
| `results/fit_audit/*.json` | what each scaler learned (used by the tests to prove it saw training data only) |
| `results/tool_demo/`, `results/tool_demo_summary.csv` | output of the leakage-free split tool on DeepLoc and its identity summary vs random/partition splits |
| `figures/leakage_gap_bars.png` | gap per model, one panel per metric, error bars = gap_std |
| `figures/scores_random_vs_simaware.png` | the scores themselves, random vs similarity-aware, side by side |
| `figures/identity_bin_plot.png` | **key figure:** accuracy vs identity of the test protein to its closest training protein; columns = split type, rows = feature set; `n` under each bin; hollow marker + `*` = fewer than 30 proteins. `identity_bin_plot_<features>.png` show one feature set each |
| `figures/identity_distribution.png` | histogram and ECDF of best-hit identity for random vs similarity-aware test sets |
| `figures/confusion_<split type>_<model>_<features>.png` | row-normalised confusion matrix of the best learned model (by macro-F1) per split type |
| `figures/class_distribution_{deeploc,hpa}.png` | class counts after filtering |
| `figures/tool_demo_identity.png` | identity ECDF: tool split vs random split vs DeepLoc partitions |
| `data/processed/removal_log.csv`, `removal_summary.csv` | every removed protein and its reason, with counts per class and partition |
| `data/processed/data_facts_check.csv` | every fact stated in the brief, checked against the real files |

### Improvement round (what changed after the baseline, and why)

One improvement round was used (max 3), chosen **only** by inner cross-validation on training sets (EXPERIMENT_LOG E5):
the Logistic Regression C grid was widened from {0.01, 0.1, 1, 10} to {0.0001 … 10}, and a square-root transform of the
composition features was added for Logistic Regression. Before → after on the test splits (reported after the decision):
LogReg AAC+DPC similarity-aware accuracy 0.549 → 0.562, gap 0.030 → 0.017. LogReg ESM-2: 0.751 → 0.751, gap 0.017 → 0.018.
Random Forest and Homology-NN were unchanged. Baseline numbers are kept in `experiment_records/baseline_run1/`.

## Glossary

- **Homology / homolog:** two proteins are homologous if they descend from a common ancestor. Homologs often have
  similar sequences and often (but not always) the same location in the cell.
- **Sequence identity:** the fraction of aligned positions where two sequences have the same amino acid. Here it is
  MMseqs2's `fident`, measured over the aligned region only. That is why the coverage columns `qcov`/`tcov` are stored too.
- **MMseqs2:** a fast program that searches for similar protein sequences (like BLAST, but much faster), and can
  also cluster sequences.
- **Leakage (homology leakage):** information from the test set "leaking" into training. Here, it is a close homolog of
  a test protein being present in the training set, which makes the test easier than real use.
- **Partition:** DeepLoc 2.0 divided its proteins into 5 groups (partitions) so that similar proteins fall in the same
  group. Training on 4 and testing on the 5th is our similarity-aware split.
- **Accuracy:** fraction of test proteins predicted correctly. It can look good on imbalanced data by favouring big classes.
- **Macro-F1:** F1 (the balance of precision and recall) computed for each class, then averaged, so every class counts
  equally regardless of its size.
- **MCC (Matthews correlation coefficient):** a single correlation-like score between true and predicted classes,
  from −1 to 1 (0 = no better than chance). It is robust to class imbalance.
- **Inner cross-validation:** splitting the *training* set again to choose hyperparameters, so the test set is never
  used for any decision.

## Known limitations

- Simple composition features (order beyond neighbouring pairs is lost) and simple models.
- One dataset (DeepLoc 2.0 SwissProt), filtered to single-label proteins in 5 of 10 compartments.
- Label noise: isoforms of one gene often carry different labels.
- MMseqs2 identity (over the aligned region) is only a proxy for homology, and it depends on search settings.
- The DeepLoc partitions still contain some cross-partition similarity (isoforms; 1.2% of test proteins with a >90% hit).
- HPA is small (1,260), has no Extracellular class, and its sequences are much shorter than DeepLoc's.
- ESM-2 8M is a small language model. Sequences longer than 1,022 residues were truncated (2,104 DeepLoc, 53 HPA proteins).
- Random and partition test sets differ in size and class mix.

## Deviations from the proposal and the brief

All deviations, with evidence, are in [DECISIONS.md](DECISIONS.md) (Part A). In short:

| Planned | Actual | Why |
|---|---|---|
| Install Miniforge | Used the existing Miniconda with conda-forge/bioconda channels | conda was already installed |
| torch/transformers from conda | pip wheels inside the conda env (CPU build) | smallest official CPU build |
| Splits made in step 4 | Splits made at the start of step 3 | step 3 (identity) needs them first |
| One `features_aac_dpc.parquet` | One file per dataset | keeps HPA separate from training data |
| Proposal: composition features only | Also ESM-2 (required by the brief) | brief overrides proposal |
| LogReg C ∈ {0.01…10}, no transform | C ∈ {0.0001…10}, sqrt transform (LogReg only) | improvement round chosen by training-set CV |
| RF partition seeds "if time permits" | seed 0 main; seeds 1–4 as a supplement with the same hyperparameters | cheaper; shows seed effect is tiny |
| — | Added an HPA accuracy-by-length table and a tool-demo step (07) | explain the HPA surprise; demo the tool |
| DataSAIL (optional) | skipped | optional |

Only two deviations affect interpretation, both of them HPA/partition findings rather than method changes. The
partitions contain a little residual similarity, so the measured gap is if anything an underestimate. And HPA differs from
DeepLoc in sequence length, so the HPA check is not a clean replication of the gap.

## Runtime (measured on the clean from-scratch run)

Measured on a 12-thread CPU-only laptop by `bash run_all.sh --clean` (log: `logs/run_all_clean.log`).

| Step | Time |
|---|---|
| 00_download_data (files already downloaded; checksums only) | 0 min 1 s |
| 01_prepare_data | 0 min 5 s |
| 02_features (AAC+DPC and ESM-2 embeddings) | 86 min 7 s |
| 03_mmseqs_identity (10 splits) | 17 min 55 s |
| 04_splits_and_models (tuning + 5 extra RF seeds) | 67 min 59 s |
| 05_metrics_and_plots | 0 min 24 s |
| 06_hpa_eval | 7 min 5 s |
| 07_tool_demo | 2 min 29 s |
| tests (34 passed) | 0 min 8 s |
| **Total** | **about 3 h 2 min** |

The clean run reproduced the earlier run exactly: all 122 CSV files in `results/` are identical (largest numeric
difference 0). A first run also downloads the data (about 1 minute on a normal connection) and the ESM-2 weights.
