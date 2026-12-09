# DECISIONS.md: choices and deviations

The project brief left some choices open and fixed others. Below, **Part A** lists every
deviation from the brief or the proposal, in the required table format. **Part B** lists choices
the brief left open and why I made them.

## Part A: Deviations from the plan

| # | Date/time (PKT) | What the plan said | What I did instead | Why (evidence) | Effect on results |
|---|---|---|---|---|---|
| 1 | 2026-12-09 15:50 | Install Miniforge if conda/mamba is missing | Used the Miniconda already installed in `~/miniconda3` (conda 26.5.3), with `--override-channels -c conda-forge -c bioconda` so every package comes from conda-forge/bioconda, as with Miniforge | conda was already present (`~/miniconda3/bin/conda`). A second conda install would only add confusion | none |
| 2 | 2026-12-09 15:52 | PyTorch CPU and `transformers` (conda or pip) | Installed with pip *inside* the conda env: `torch` from the official CPU wheel index, `transformers` from PyPI | The CPU wheel is the smallest official build. Both are recorded in `environment.yml` under `pip:` | none |
| 3 | 2026-12-09 16:00 | Splits are made in `04_splits_and_models.py`; identity in `03_mmseqs_identity.py` | The 10 splits are created at the start of `03_mmseqs_identity.py`, and step 04 loads them | The identity search (step 3) needs the splits, and the step order is 03 then 04. Creating them in 04 would have meant running 04 twice | none (same splits, deterministic) |
| 4 | 2026-12-09 16:00 | `features_aac_dpc.parquet` for both datasets | Two files: `features_aac_dpc_deeploc.parquet` and `features_aac_dpc_hpa.parquet` | Keeps the external HPA set physically separate from the training data, which makes accidental mixing harder | none |
| 5 | 2026-12-09 | Proposal: AAC+DPC features only | Also used ESM-2 8M embeddings (as the brief requires) | The brief overrides the proposal here. ESM-2 adds a stronger, learned representation for comparison | adds a result; nothing removed |
| 6 | 2026-12-09 | Removal reasons: multi-label, other class, too short, non-standard | Added a 5th reason, "no label" (0 proteins have no compartment flag) | Every protein must get a logged reason. Checked: 0 such proteins in either file | none |
| 7 | 2026-12-09 | Step list ends with step 06 | Added `src/07_tool_demo.py` for the leakage-free split tool demo (section 13) | Keeps the reusable tool itself free of project-specific plotting | none |

| 8 | 2026-12-09 16:10 | Run long jobs in the background | Ran ESM-2 first together with MMseqs2, then stopped ESM-2 and resumed it alone | Running both at once (12 threads each on 12 CPUs) raised the ESM-2 projection to ~300 min; alone it took 74 min (EXPERIMENT_LOG E1/E3) | none (resumed from saved chunks; ESM-2 is deterministic) |
| 9 | 2026-12-09 17:40 | RF on partition splits: fixed seed; "also repeat 5 seeds if time permits" | Main result uses seed 0. Seeds 1–4 were run as a supplement with the hyperparameters chosen for seed 0 (no new inner CV) | Halves the cost. The supplement only measures seed sensitivity: ±0.0015 accuracy (E6) | none |
| 10 | 2026-12-09 18:55 | LogReg C ∈ {0.01, 0.1, 1, 10}; optional log/sqrt transform | C ∈ {0.0001 … 10} (11 values) and a sqrt transform of AAC+DPC **for LogReg only** | Improvement round 1, chosen by inner CV on training sets only (E5). Trees are unaffected by monotone transforms, so RF keeps raw values | minor: LogReg AAC+DPC gap 0.030 → 0.017 (reported before/after) |
| 11 | 2026-12-09 19:15 | HPA: report results | Added a descriptive HPA accuracy-by-length table | Needed to explain the surprising HPA results (surprise rule, E7); purely descriptive, no tuning | affects interpretation of HPA only: HPA differs from DeepLoc in length, not only homology |
| 12 | 2026-12-09 | Use the DeepLoc partitions as the similarity-aware split | Used them unchanged, but report that MMseqs2 finds hits >30% for 57% and >90% for 1.2% of partition test proteins, mostly short local alignments and cross-partition isoforms | Brief: "report honestly what is found" (E2) | affects interpretation slightly: the measured gap is, if anything, an underestimate |
| 13 | 2026-12-09 | Tool: report max train/test identity | The tool's verification also reports the maximum identity among hits covering ≥80% of the query | Clustering controls identity *at* ≥80% coverage, so this is the number the threshold should be compared with | none |
| 14 | 2026-12-09 | Folder layout of section 6 | Added `src/experiments/` (improvement-loop experiment), `experiment_records/` (baseline numbers kept outside `results/`, which a clean run deletes), `environment.lock.yml` (full exact package list) | Keeps the before/after evidence after a clean re-run | none |
| 15 | 2026-12-09 | DataSAIL optional | Skipped | Optional per the brief; time went to the clean reproducibility re-run | none |

See EXPERIMENT_LOG.md for the evidence behind each row.

## Part B: Choices left open by the brief

| Topic | Choice | Reason |
|---|---|---|
| Thread count | `threads: auto` = `os.cpu_count()` = 12 logical CPUs (i5-1235U, 10 cores / 12 threads, 16 GB RAM) | Uses the whole CPU. RF uses all cores *inside* one forest, and its CV fits run one at a time to keep RAM low (only ~6 GB was free) |
| Label order | Nucleus, Cytoplasm, Extracellular, Cell membrane, Mitochondrion | Same order in every table and plot (largest class first) |
| Order of removal reasons | multi-label → no label → other class → too short → non-standard | Each protein is logged once, under the first reason that applies |
| ESM-2 truncation | First 1022 residues kept (N-terminus) | The model allows 1024 tokens including BOS/EOS. Many localisation signals (signal peptides, mitochondrial transit peptides) sit at the N-terminus |
| ESM-2 batching | Length-sorted, at most 8192 padded tokens per batch, checkpoint every 1000 proteins | Bounds RAM (attention memory grows with batch × length²) and lets a crash resume |
| ESM-2 pooler | `EsmModel(..., add_pooling_layer=False)` | The pooler weights are not in the checkpoint (randomly initialised) and are not used: we pool the last hidden layer ourselves |
| Best MMseqs2 hit | Highest bit score; ties → higher fident | As specified. Bit score, unlike identity, takes alignment length into account, so a short identical fragment does not win |
| `fident` meaning | MMseqs2 `fident` = identical positions / alignment length (over the aligned region only) | A value of 1.0 can come from a partial alignment, so coverage (`qcov`, `tcov`) is stored too |
| Identity bins | `[0, 0.3)` incl. no hit, `[0.3, 0.5)`, `[0.5, 0.9)`, `[0.9, 1.0]`; the code's upper edge 1.0001 includes 100% | Left-closed as required |
| Inner CV for model selection | Stratified 3-fold on the training set (shuffled; seed = split seed for random splits, 0 for partition splits) for both split types | As specified. For partition splits the inner folds are random, so the inner-CV score is itself optimistic. It is only used to *choose* hyperparameters, never reported as a result |
| RF seed for partition splits | `random_state = 0` (config `models.rf.partition_seed`) | Spec: a fixed seed per run |
| Macro-F1 on HPA | Averaged over the 4 classes present in HPA; "Extracellular" predictions still count as errors (they lower recall of the true class) | HPA has no Extracellular proteins, so F1 for that class is undefined |
| Bootstrap CI of the gap | 1000 resamples of test proteins within each split; per-split metric → mean per split type → difference | Captures test-set sampling noise only (models are not retrained). The ±std column covers the split-to-split spread |
