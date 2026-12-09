"""Step 4: train and evaluate every model on every split (training data only!).

For each of the 10 splits (made in step 3) and each feature set (AAC+DPC, ESM-2):
  - Logistic Regression: Pipeline(StandardScaler -> LogisticRegression). C is chosen
    from config models.logreg.C_grid by inner stratified 3-fold CV on the TRAINING set
    (macro-F1). A brand-new pipeline is built for every split, so no fitted scaler is reused.
  - Random Forest: 500 trees, class_weight="balanced", min_samples_leaf picked by the
    same inner CV on the training set.
Plus, once per split (no features needed):
  - Homology nearest neighbour: copy the label of the best MMseqs2 training hit
    (from step 3); if there is no hit, predict the most common training label.

Outputs:
  results/predictions/<split>_<model>_<features>.csv   id, true, pred, best_identity, no_hit
  results/hyperparams/<split>_<model>_<features>.json  chosen hyperparameters + inner-CV scores
  results/fit_audit/<split>_logreg_<features>.json     scaler means (lets the tests prove the
                                                       scaler was fit on training data only)
Finished (split, model, features) combinations are skipped on re-run.
"""
import argparse
import hashlib
import json
import time

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from common import (load_clean, load_config, load_split, n_threads, path, set_seeds,
                    split_names, split_type)


# ---------------------------------------------------------------------
# Features
# ---------------------------------------------------------------------
def load_features(cfg: dict, dataset: str, feature_set: str, model: str | None = None) -> pd.DataFrame:
    """Feature matrix as a DataFrame indexed by protein id (with the model-specific transform, if any)."""
    d = path(cfg, "processed_dir")
    if feature_set == "aac_dpc":
        X = pd.read_parquet(d / f"features_aac_dpc_{dataset}.parquet").set_index("id")
        if model == "logreg" and cfg["models"]["logreg_aac_dpc_transform"] == "sqrt":
            # square root spreads out small fractions (most dipeptides are rare)
            X = np.sqrt(X)
        return X
    if feature_set == "esm2":
        ids = (d / f"esm2_8M_{dataset}_ids.txt").read_text().split()
        return pd.DataFrame(np.load(d / f"esm2_8M_{dataset}.npy"), index=ids)
    raise ValueError(feature_set)


# ---------------------------------------------------------------------
# Models
# ---------------------------------------------------------------------
def make_search(cfg: dict, model: str, seed: int) -> GridSearchCV:
    """A fresh (unfitted) model + hyperparameter search. Called once per split."""
    m = cfg["models"]
    # Inner CV folds are made from the training data that is passed to .fit() only.
    inner = StratifiedKFold(n_splits=m["inner_cv_folds"], shuffle=True, random_state=seed)
    if model == "logreg":
        pipe = Pipeline([
            ("scaler", StandardScaler()),  # fit inside each CV fold / on the training set only
            ("clf", LogisticRegression(class_weight="balanced", max_iter=m["logreg"]["max_iter"],
                                       solver=m["logreg"]["solver"], random_state=seed)),
        ])
        grid = {"clf__C": m["logreg"]["C_grid"]}
        # logistic regression is cheap, so the CV fits run in parallel
        return GridSearchCV(pipe, grid, cv=inner, scoring=m["inner_cv_scoring"], n_jobs=n_threads(cfg))
    if model == "rf":
        rf = RandomForestClassifier(n_estimators=m["rf"]["n_estimators"], max_features=m["rf"]["max_features"],
                                    class_weight="balanced", random_state=seed, n_jobs=n_threads(cfg))
        grid = {"min_samples_leaf": m["rf"]["min_samples_leaf_grid"]}
        # the forest itself already uses every core, so CV fits run one after another (saves RAM)
        return GridSearchCV(rf, grid, cv=inner, scoring=m["inner_cv_scoring"], n_jobs=1)
    raise ValueError(model)


def model_seed(cfg: dict, split: str) -> int:
    """Random splits use their own seed; partition splits use the fixed partition seed."""
    if split_type(split) == "random":
        return int(split.replace("random_seed", ""))
    return cfg["models"]["rf"]["partition_seed"]


def ids_hash(ids) -> str:
    """Short fingerprint of a list of ids (to record which proteins a model was trained on)."""
    return hashlib.sha256("\n".join(sorted(ids)).encode()).hexdigest()[:16]


def fit_and_predict(cfg, model, feature_set, X, labels, train, test, seed):
    """Fit model on the training ids only, predict the test ids. Returns (pred, info, search)."""
    set_seeds(seed)
    search = make_search(cfg, model, seed)
    t0 = time.time()
    search.fit(X.loc[train].to_numpy(), labels.loc[train].to_numpy())   # TRAINING data only
    pred = search.predict(X.loc[test].to_numpy())                       # test data is only predicted
    info = {"model": model, "feature_set": feature_set, "seed": seed,
            "best_params": search.best_params_, "inner_cv_best_macro_f1": search.best_score_,
            "inner_cv_scores": {str(p): s for p, s in zip(search.cv_results_["params"],
                                                         search.cv_results_["mean_test_score"])},
            "n_train": len(train), "n_test": len(test), "train_ids_hash": ids_hash(train),
            "fit_seconds": round(time.time() - t0, 1)}
    return pred, info, search


def save_predictions(cfg, name, test, labels, pred, ident) -> None:
    """Write one prediction file: one row per test protein."""
    out = pd.DataFrame({"id": test, "true": labels.loc[test].values, "pred": pred})
    out = out.merge(ident[["test_id", "fident", "no_hit"]].rename(columns={"test_id": "id", "fident": "best_identity"}),
                    on="id", how="left")
    assert len(out) == len(test) and out["id"].is_unique
    out.to_csv(path(cfg, "predictions_dir") / f"{name}.csv", index=False)


def homology_nn(labels: pd.Series, train: list, ident: pd.DataFrame) -> np.ndarray:
    """Predict the label of the best MMseqs2 training hit; no hit -> most common training label."""
    majority = labels.loc[train].value_counts().idxmax()
    train_set = set(train)
    # every best hit must be a training protein (never a test protein, never itself)
    assert ident["best_target"].dropna().isin(train_set).all()
    return np.array([labels[t] if isinstance(t, str) else majority for t in ident["best_target"]])


def rf_extra_seeds(cfg, features, labels) -> None:
    """Supplementary: refit the Random Forest on each partition split with extra seeds, re-using the
    min_samples_leaf chosen for the main seed, to show how much RF results depend on the seed.
    Writes results/predictions_rf_seeds/<split>_rf_<features>_seed<s>.csv."""
    out_dir = path(cfg, "predictions_dir").parent / "predictions_rf_seeds"
    out_dir.mkdir(exist_ok=True)
    m = cfg["models"]["rf"]
    for k in range(cfg["n_partitions"]):
        split = f"partition_{k}"
        train, test = load_split(cfg, split)
        for fs in cfg["feature_sets"]:
            X = features[(fs, "rf")]
            chosen = json.loads((path(cfg, "hyperparams_dir") / f"{split}_rf_{fs}.json").read_text())["best_params"]
            for seed in m["partition_extra_seeds"]:
                f = out_dir / f"{split}_rf_{fs}_seed{seed}.csv"
                if f.exists():
                    continue
                set_seeds(seed)
                rf = RandomForestClassifier(n_estimators=m["n_estimators"], max_features=m["max_features"],
                                            class_weight="balanced", random_state=seed, n_jobs=n_threads(cfg),
                                            **chosen)
                rf.fit(X.loc[train].to_numpy(), labels.loc[train].to_numpy())   # training data only
                pred = rf.predict(X.loc[test].to_numpy())
                pd.DataFrame({"id": test, "true": labels.loc[test].values, "pred": pred}).to_csv(f, index=False)
                print(f"[{split}] rf/{fs} extra seed {seed}: accuracy {np.mean(pred == labels.loc[test].values):.3f}",
                      flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--splits", nargs="*", help="only these splits (default: all 10)")
    args = parser.parse_args()
    cfg = load_config()
    res = path(cfg, "results_dir")
    hp_dir, audit_dir = path(cfg, "hyperparams_dir"), path(cfg, "audit_dir")
    df = load_clean(cfg, "deeploc")
    labels = df.set_index("id")["label"]
    features = {(fs, model): load_features(cfg, "deeploc", fs, model)
                for fs in cfg["feature_sets"] for model in ["logreg", "rf"]}
    for (fs, model), X in features.items():
        assert set(X.index) == set(labels.index), f"{fs}: feature ids do not match the clean table"
        print(f"Features {fs} for {model}: {X.shape}")

    t_start = time.time()
    for split in args.splits or split_names(cfg):
        train, test = load_split(cfg, split)
        assert not set(train) & set(test)
        ident = pd.read_csv(res / f"identity_{split}.csv", dtype={"test_id": str, "best_target": str})
        assert list(ident["test_id"]) == list(test), "identity table must list the test ids in split order"
        seed = model_seed(cfg, split)

        # 1) Homology nearest neighbour (no features)
        name = f"{split}_homology_nn_none"
        pred = homology_nn(labels, train, ident)
        save_predictions(cfg, name, test, labels, pred, ident)
        print(f"[{split}] homology_nn: accuracy {np.mean(pred == labels.loc[test].values):.3f}")

        # 2) Learned models
        for fs in cfg["feature_sets"]:
            for model in ["logreg", "rf"]:
                X = features[(fs, model)]
                name = f"{split}_{model}_{fs}"
                if (path(cfg, "predictions_dir") / f"{name}.csv").exists() and (hp_dir / f"{name}.json").exists():
                    print(f"[{split}] {model}/{fs}: done earlier, skipping")
                    continue
                pred, info, search = fit_and_predict(cfg, model, fs, X, labels, train, test, seed)
                save_predictions(cfg, name, test, labels, pred, ident)
                (hp_dir / f"{name}.json").write_text(json.dumps(info, indent=1))
                if model == "logreg":
                    # Record what the scaler learned; the tests recompute this from the training ids.
                    scaler = search.best_estimator_.named_steps["scaler"]
                    (audit_dir / f"{name}.json").write_text(json.dumps(
                        {"split": split, "feature_set": fs, "train_ids_hash": info["train_ids_hash"],
                         "scaler_mean": scaler.mean_.tolist(), "n_samples_seen": int(scaler.n_samples_seen_)}))
                acc = np.mean(pred == labels.loc[test].values)
                print(f"[{split}] {model}/{fs}: best {info['best_params']}, inner-CV macro-F1 "
                      f"{info['inner_cv_best_macro_f1']:.3f}, test accuracy {acc:.3f}, "
                      f"{info['fit_seconds']:.0f}s (total {(time.time() - t_start) / 60:.1f} min)", flush=True)

    if not args.splits and cfg["models"]["rf"].get("partition_extra_seeds"):
        print("Supplementary: extra Random Forest seeds on the partition splits")
        rf_extra_seeds(cfg, features, labels)


if __name__ == "__main__":
    main()
