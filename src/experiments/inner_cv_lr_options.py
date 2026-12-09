"""Improvement-loop experiment (uses TRAINING data only, never test or HPA).

For the training set of each of the 10 splits, run the same inner stratified 3-fold CV as step 4
for Logistic Regression and record the best inner-CV macro-F1 under:
  - AAC+DPC features: no transform vs square-root transform
  - a wider C grid (the baseline grid BASELINE_C is a subset of it)
The setting with the higher mean inner-CV score over the 10 training sets is chosen.
(Random Forests are unaffected by the square-root transform: trees only use the order of values.)

Output: experiment_records/inner_cv_lr_options.csv
Usage:  python src/experiments/inner_cv_lr_options.py
"""
import importlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import GridSearchCV

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import load_clean, load_config, load_split, path, split_names  # noqa: E402

step4 = importlib.import_module("04_splits_and_models")
WIDE_C = [0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100]
BASELINE_C = [0.01, 0.1, 1, 10]  # the C grid of the baseline run (E4)


def main() -> None:
    cfg = load_config()
    out_dir = path(cfg, "results_dir").parent / "experiment_records"
    out_dir.mkdir(exist_ok=True)
    labels = load_clean(cfg, "deeploc").set_index("id")["label"]
    raw = step4.load_features(cfg, "deeploc", "aac_dpc")  # no model given -> untransformed values
    variants = {("aac_dpc", "none"): raw, ("aac_dpc", "sqrt"): np.sqrt(raw),
                ("esm2", "none"): step4.load_features(cfg, "deeploc", "esm2")}
    old_grid = set(BASELINE_C)
    rows = []
    for split in split_names(cfg):
        train, _ = load_split(cfg, split)          # the test ids are never loaded into the model
        seed = step4.model_seed(cfg, split)
        for (fs, transform), X in variants.items():
            search = step4.make_search(cfg, "logreg", seed)
            search.set_params(param_grid={"clf__C": WIDE_C})
            search.fit(X.loc[train].to_numpy(), labels.loc[train].to_numpy())
            res = pd.DataFrame({"C": [p["clf__C"] for p in search.cv_results_["params"]],
                                "score": search.cv_results_["mean_test_score"]})
            old = res[res["C"].isin(old_grid)]
            rows.append({"split": split, "feature_set": fs, "transform": transform,
                         "best_C_wide": search.best_params_["clf__C"], "inner_f1_wide": search.best_score_,
                         "best_C_original": old.loc[old["score"].idxmax(), "C"], "inner_f1_original": old["score"].max(),
                         **{f"f1_C={c}": s for c, s in zip(res["C"], res["score"])}})
            print(f"{split} {fs}/{transform}: original grid {rows[-1]['inner_f1_original']:.4f} (C={rows[-1]['best_C_original']}), "
                  f"wide grid {search.best_score_:.4f} (C={search.best_params_['clf__C']})", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "inner_cv_lr_options.csv", index=False)
    print("\nMean inner-CV macro-F1 over the 10 training sets:")
    print(df.groupby(["feature_set", "transform"])[["inner_f1_original", "inner_f1_wide"]].agg(["mean", "std"]).round(4).to_string())
    print("\nChosen C on the wide grid:")
    print(df.groupby(["feature_set", "transform"])["best_C_wide"].value_counts().to_string())


if __name__ == "__main__":
    main()
