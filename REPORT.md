# How Much Does Sequence Similarity Between Training and Test Proteins Inflate Subcellular Localization Prediction Accuracy?

*BCS 7A Bioinformatics, final report.* Code and all outputs: this repository (`bash run_all.sh` reproduces everything).

## 1. Question

Localisation predictors are often tested on a **random** train/test split. Proteins come in families, so a random
split usually leaves a close relative (homolog) of each test protein in the training set, and a model can score
well by recalling that relative. We measure **how much this "homology leakage" inflates accuracy**. We compare a random
split with a **similarity-aware** split (the DeepLoc 2.0 partitions), for models of different strength, plus a
**Homology nearest-neighbour (Homology-NN)** baseline that only copies the label of the most similar training protein.

## 2. Data

- **DeepLoc 2.0 SwissProt set** (28,303 proteins, 5 partitions built by the DeepLoc authors so that similar proteins
  share a partition). We keep proteins with exactly **one** label from the five largest compartments: Nucleus,
  Cytoplasm, Extracellular, Cell membrane, Mitochondrion. We remove sequences with non-standard letters (34) or under
  30 residues (0). **17,786 proteins remain** (Nucleus 5,458; Cytoplasm 4,571; Extracellular 2,936; Cell membrane 2,766;
  Mitochondrion 2,055). Every removal is logged (`data/processed/removal_log.csv`).
- **Human Protein Atlas (HPA) test set** from DeepLoc 2.0, used once as an external check: after the same filter,
  1,260 proteins. **HPA has no Extracellular proteins**, so it is scored on the 4 classes present. Our models still
  predict 5 classes, and an "Extracellular" prediction counts as an error.

## 3. Methods (short)

| | |
|---|---|
| **Random split** | pool all proteins, stratified 80/20 split, seeds 0–4 (5 splits, 3,558 test proteins each) |
| **Similarity-aware split** | train on 4 DeepLoc partitions, test on the 5th, rotated (5 splits, 3,424–3,643 test proteins) |
| **Identity** | MMseqs2 `easy-search` (sensitive: `-s 7.5 -e 10 --max-seqs 1000`) of every test protein against its training set; best hit = highest bit score; identity = `fident` |
| **Features** | (A) amino-acid + dipeptide composition, 420 numbers; (B) ESM-2 8M protein language model, mean of last layer, 320 numbers (sequences truncated to 1,022 residues) |
| **Models** | Logistic Regression (scaled; C chosen by inner 3-fold CV on the training set), Random Forest (500 trees, balanced classes, min_samples_leaf by inner CV), Homology-NN (copy label of best MMseqs2 hit; no hit → most common training class) |
| **Metrics** | accuracy, macro-F1, MCC; mean ± std over the 5 splits of each type; **leakage gap = random − similarity-aware**; gap std = √(var_random + var_simaware); bootstrap 95% CI over test proteins |

No hyperparameter, scaler or other choice ever used test or HPA data (checked by automated tests).

## 4. How similar are the test sets to the training sets?

| Split type | Mean best identity | Test proteins with best hit > 30% | > 50% | > 90% | No hit |
|---|---|---|---|---|---|
| Random (5 seeds) | 0.539 | 79.4% | 43.7% | **12.6%** | 3.9% |
| Similarity-aware (5 partitions) | 0.356 | 56.9% | 9.0% | **1.2%** | 7.1% |

The random split leaves a near-copy (>90% identity) in training for about 1 in 8 test proteins. The partition split
does so for about 1 in 80 (`figures/identity_distribution.png`). DeepLoc states its partitions share ≤30% identity, but
our sensitive MMseqs2 search still finds hits above 30% for 57% of test proteins. Most of these are **short local
alignments** (median query coverage 0.39 in the 30–50% bin), not full-length homologs. Of the 208 test proteins
with a >90% hit, **151 are splice isoforms of the same UniProt entry placed in another partition** (e.g. `O94762-2` vs
`O94762`). We report this as found. It is a small amount of residual leakage in the public partitions.

## 5. Main result: the leakage gap

Mean ± std over 5 splits per type (`results/leakage_gap_table.csv`, `figures/leakage_gap_bars.png`):

| Model | Features | Accuracy random | Accuracy sim-aware | **Gap accuracy** | **Gap macro-F1** | **Gap MCC** |
|---|---|---|---|---|---|---|
| Homology-NN | none (MMseqs2) | 0.774 ± 0.006 | 0.607 ± 0.017 | **+0.167 ± 0.018** | +0.189 ± 0.025 | +0.221 ± 0.023 |
| Random Forest | AAC+DPC | 0.646 ± 0.011 | 0.580 ± 0.025 | **+0.066 ± 0.027** | +0.075 ± 0.024 | +0.088 ± 0.036 |
| Logistic Reg. | AAC+DPC | 0.579 ± 0.006 | 0.562 ± 0.018 | **+0.017 ± 0.019** | +0.020 ± 0.015 | +0.023 ± 0.025 |
| Random Forest | ESM-2 | 0.776 ± 0.010 | 0.727 ± 0.016 | **+0.049 ± 0.019** | +0.050 ± 0.017 | +0.064 ± 0.025 |
| Logistic Reg. | ESM-2 | 0.769 ± 0.010 | 0.751 ± 0.016 | **+0.018 ± 0.019** | +0.020 ± 0.017 | +0.024 ± 0.025 |

Full macro-F1 and MCC values for both split types are in the CSV. All bootstrap 95% CIs of the gaps are above zero
(e.g. Homology-NN accuracy gap [+0.158, +0.177]; LogReg ESM-2 [+0.008, +0.026]). For reference, always predicting
"Nucleus" gives accuracy 0.307 and macro-F1 ≈ 0.09.

**Reading the table.**
1. **Every model scores higher on the random split**, so random splits do inflate performance.
2. **The pure similarity baseline is inflated most** (+0.17 accuracy, +0.22 MCC). Under a random split, simply copying
   the closest relative's label scores 0.774, which is *as good as the best ESM-2 model* and much better than the
   composition models. Under the similarity-aware split it falls to 0.607, clearly below both ESM-2 models.
3. **Flexible models are inflated more than simple ones.** Random Forests (which can memorise individual training
   proteins) show 3–4× the gap of Logistic Regression on the same features.
4. **ESM-2 features beat composition features by a wide margin** on the honest split (0.75 vs 0.56–0.58 accuracy)
   and lose relatively little when the split becomes similarity-aware.
5. Per compartment (`results/per_compartment_f1.csv`), the drop is largest for Mitochondrion and Cytoplasm
   (e.g. RF AAC+DPC F1 0.54 → 0.43 and 0.55 → 0.48). Homology-NN loses 0.12–0.26 F1 in every class.

## 6. Accuracy versus identity to the closest training protein

`figures/identity_bin_plot.png` (data: `results/identity_bin_accuracy.csv`; bins left-closed; "no hit" in the lowest bin;
no bin has fewer than 30 proteins):

| Accuracy (pooled over 5 splits) | <30% / no hit | 30–50% | 50–90% | ≥90% |
|---|---|---|---|---|
| *n test proteins, random / sim-aware* | 3,592 / 7,564 | 6,346 / 8,519 | 5,585 / 1,494 | 2,267 / 209 |
| Homology-NN, random / sim-aware | 0.578 / 0.556 | 0.732 / 0.630 | 0.897 / 0.724 | 0.899 / 0.641 |
| RF AAC+DPC, random / sim-aware | 0.520 / 0.550 | 0.572 / 0.591 | 0.715 / 0.679 | 0.886 / 0.550 |
| LogReg ESM-2, random / sim-aware | 0.703 / 0.734 | 0.745 / 0.758 | 0.817 / 0.813 | 0.823 / 0.670 |

What the figure shows:
- **Accuracy rises with identity** in the random split for every model. It rises most for Homology-NN (0.58 → 0.90) and
  for the Random Forest on composition (0.52 → 0.89: it effectively recognises near-copies). It rises least for
  Logistic Regression on ESM-2 (0.70 → 0.82).
- **The two split types differ mainly in their *mix* of bins.** Within the low and middle bins, the learned models
  score about the same on both split types (e.g. RF AAC+DPC 0.52 vs 0.55 below 30%). But 44% of random-split test
  proteins sit in the two high-identity bins, against 10% for the partitions. So most of the leakage gap is explained
  by how many easy, close-homolog test proteins each split contains.
- The **≥90% bin in the similarity-aware split is lower** than the 50–90% bin. Investigation (EXPERIMENT_LOG E2/E4):
  151 of those 209 proteins are isoforms of the same gene as their best hit, and isoforms are often annotated to
  *different* compartments. Homology-NN gets only 0.57 on them versus 0.83 on the other 58.
- Proteins **without any MMseqs2 hit** are hard for Homology-NN (0.26–0.33, it falls back to "Nucleus"), while ESM-2
  models still reach 0.64–0.75 on them. The language model generalises beyond detectable homology.

## 7. External check on HPA

Final models were trained **once on all 17,786 DeepLoc proteins** (hyperparameters re-chosen by inner CV on that set)
and evaluated **once** on HPA (`results/hpa_results.csv`). 67% of HPA proteins have a >30% hit in DeepLoc, 17% >50%,
4% (51) >90%; 197 have no hit (`results/hpa_identity_summary.csv`).

| Model | Features | Accuracy | Macro-F1 (4 classes) | MCC | "Extracellular" predictions (all wrong) |
|---|---|---|---|---|---|
| Homology-NN | none | **0.585** | **0.552** | **0.376** | 59 |
| Random Forest | ESM-2 | 0.507 | 0.489 | 0.319 | 101 |
| Logistic Reg. | ESM-2 | 0.488 | 0.476 | 0.314 | 61 |
| Random Forest | AAC+DPC | 0.337 | 0.364 | 0.193 | 497 |
| Logistic Reg. | AAC+DPC | 0.333 | 0.343 | 0.168 | 319 |

All models do worse on HPA than on the DeepLoc similarity-aware split. Investigation (EXPERIMENT_LOG E6) found a clear
**dataset shift in sequence length**. HPA sequences are short (median 174 residues vs 437 in DeepLoc). In DeepLoc,
74% of proteins ≤100 residues are Extracellular, so the composition models learned "very short means
extracellular". On HPA proteins ≤100 residues, RF AAC+DPC predicts Extracellular 88% of the time (accuracy 0.06). On
HPA proteins longer than 200 residues its accuracy is 0.52–0.54, close to its DeepLoc similarity-aware level
(`results/hpa_accuracy_by_length.csv`). ESM-2 models are much less affected. On HPA, the simple Homology-NN is the
best model, helped by the 51 HPA proteins with a >90% DeepLoc relative (accuracy 0.88 on those). Because HPA was
never used for tuning, these numbers are honest, but they mainly show that HPA differs from DeepLoc in more ways than
homology. They are not a clean second measurement of the leakage gap.

## 8. Interpretation

- **A large gap means a model's score depends heavily on having close relatives in training.** Its random-split
  score then overstates how well it works on genuinely new protein families. A small gap means the model learned
  signals that transfer.
- **Homology-NN shows the size of the effect:** about 0.17 accuracy (0.22 MCC) can be gained by similarity alone. Under a
  random split, this zero-learning baseline is indistinguishable from an ESM-2 model. Only the similarity-aware split
  reveals that the ESM-2 models are genuinely better (0.73–0.75 vs 0.61).
- **How much of each learned model's random-split accuracy is "similarity"?** Taking the gap as the inflated part:
  about 10% of RF AAC+DPC's random-split accuracy (0.066/0.646), 6% of RF ESM-2's, and about 2–3% of either
  Logistic Regression. Composition features carry little signal on their own (0.56–0.58 honest accuracy), and a
  flexible model on them gains extra accuracy mainly by recognising near-copies (≥90% bin: 0.89 random vs 0.55 sim-aware).
- **ESM-2 vs AAC+DPC:** ESM-2 is better on every split, in every identity bin, and on HPA. Its honest accuracy (0.75) is
  close to its random-split accuracy (0.77).
- **Regularisation matters.** In improvement round 1 (chosen by training-set CV only), stronger regularisation of the
  AAC+DPC Logistic Regression (C = 0.001–0.003 instead of 0.01–10) together with a square-root transform raised its
  similarity-aware accuracy (0.549 → 0.562) and shrank its gap (0.030 → 0.017). A model that memorises less leaks less.

## 9. Limitations

1. **Simple features and models.** Composition features ignore residue order beyond pairs, and they miss sorting signals
   such as signal peptides and transit peptides at specific positions.
2. **One dataset, filtered.** Only DeepLoc 2.0 SwissProt, only single-label proteins, only 5 of 10 compartments (37.2% of
   proteins were removed, mostly multi-label). Multi-label proteins, which are common in reality, are not studied.
3. **MMseqs2 identity is a proxy for homology.** It is measured over the aligned region only, so short local matches can
   show high identity. Results depend on the search settings (sensitivity 7.5, E-value 10).
4. **The similarity-aware split is not perfectly leakage-free** (isoforms across partitions, about 1% of test proteins
   with >90% hits). The true gap may be slightly *larger* than measured.
5. **Label noise.** Isoforms of one gene often carry different labels, and annotation evidence varies between proteins.
6. **HPA is small (1,260), has no Extracellular class, and differs in length distribution**, so it cannot cleanly confirm the gap.
7. **ESM-2 8M is the smallest ESM-2 model.** Sequences longer than 1,022 residues (2,104 proteins) were truncated to their
   start. Larger models would likely score higher.
8. **Different test sets.** Random test sets (3,558 proteins) and partition test sets (3,424–3,643, with a different class
   mix) are not identical, so part of each gap may reflect composition differences. The ± values capture split-to-split spread only.
9. Hyperparameters for the partition splits were chosen with *random* inner CV folds (as specified), which can favour
   memorising settings. Choosing them with partition-aware inner folds could lower the gap of flexible models further.

## 10. Slide-ready summary

- **Question:** do random train/test splits inflate protein localisation accuracy through homology leakage, and by how much?
- **Setup:** DeepLoc 2.0, 17,786 single-label proteins, 5 compartments. Random split (5 seeds) vs similarity-aware
  DeepLoc partitions (5 folds). LogReg / Random Forest on composition or ESM-2 features, plus a "copy the closest
  relative" baseline (MMseqs2).
- **Random test sets are much closer to training:** 12.6% of test proteins have a >90% identical training relative, vs 1.2% for partitions.
- **Every model is inflated by random splitting.** The copy-the-relative baseline gains +0.17 accuracy (+0.22 MCC), Random
  Forests +0.05 to +0.07, Logistic Regression about +0.02.
- **Under a random split, the zero-learning baseline (0.774) looks as good as ESM-2 models (0.77).** Only the
  similarity-aware split shows ESM-2 is genuinely better (0.73–0.75 vs 0.61).
- **Accuracy climbs with identity to the closest training protein.** The gap comes mainly from random splits containing
  many more easy, close-homolog test proteins.
- **ESM-2 language-model features generalise best**: about 0.75 honest accuracy, even on proteins with no detectable homolog.
- **External HPA check:** all models drop, mostly due to a length shift (HPA proteins are short). Honest numbers, no tuning.
- **Take-home:** always evaluate localisation predictors on similarity-aware splits, and report a homology baseline next to
  the model. Our reusable split tool (`src/make_leakage_free_split.py`) makes such splits for any labelled FASTA.
