"""Sanity tests. Run after the pipeline:  pytest -q tests/

They check that the evaluation is honest: no train/test overlap, raw data unchanged,
scalers fit on training data only, correct features, stratified random splits,
every test protein predicted exactly once, and the expected direction of the leakage effect.
"""
import importlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
from common import load_clean, load_config, load_split, path, sha256, split_names, split_type  # noqa: E402

features_mod = importlib.import_module("02_features")
step4 = importlib.import_module("04_splits_and_models")
CFG = load_config()
SPLITS = split_names(CFG)
MODELS = [("homology_nn", "none")] + [(m, f) for f in CFG["feature_sets"] for m in ["logreg", "rf"]]


@pytest.fixture(scope="module")
def deeploc():
    return load_clean(CFG, "deeploc")


def test_ten_splits_exist():
    assert len(SPLITS) == 10


@pytest.mark.parametrize("split", SPLITS)
def test_train_test_never_overlap(split, deeploc):
    train, test = load_split(CFG, split)
    assert not set(train) & set(test)
    # together they cover the whole clean data set exactly once
    assert sorted(train + test) == sorted(deeploc["id"])


def test_raw_files_unchanged():
    raw = path(CFG, "raw_dir")
    for line in (raw / "CHECKSUMS.txt").read_text().strip().splitlines():
        digest, name = line.split()
        assert sha256(raw / name) == digest, f"{name} was modified"


def test_composition_features_toy_sequence():
    x = features_mod.composition("AACD")
    assert x.shape == (420,)
    aa = features_mod.AA
    assert np.isclose(x[aa.index("A")], 0.5) and np.isclose(x[aa.index("C")], 0.25)
    # dipeptides: AA, AC, CD -> each 1/3
    assert np.isclose(x[20 + aa.index("A") * 20 + aa.index("A")], 1 / 3)
    assert np.isclose(x[20 + aa.index("C") * 20 + aa.index("D")], 1 / 3)


def test_feature_shapes_and_sums():
    for ds in ["deeploc", "hpa"]:
        X = pd.read_parquet(path(CFG, "processed_dir") / f"features_aac_dpc_{ds}.parquet").set_index("id")
        assert X.shape[1] == 420
        assert np.allclose(X.iloc[:, :20].sum(axis=1), 1) and np.allclose(X.iloc[:, 20:].sum(axis=1), 1)
        assert list(X.columns[:20]) == [f"AAC_{a}" for a in features_mod.AA]
        E = np.load(path(CFG, "processed_dir") / f"esm2_8M_{ds}.npy")
        assert E.shape == (len(X), 320) and np.isfinite(E).all()


@pytest.mark.parametrize("seed", CFG["seeds"])
def test_random_splits_are_stratified(seed, deeploc):
    pooled = deeploc["label"].value_counts(normalize=True)
    lab = deeploc.set_index("id")["label"]
    for ids in load_split(CFG, f"random_seed{seed}"):
        frac = lab.loc[ids].value_counts(normalize=True)
        assert (frac - pooled).abs().max() < 0.02


@pytest.mark.parametrize("split", SPLITS)
def test_each_protein_predicted_exactly_once(split):
    _, test = load_split(CFG, split)
    for model, fs in MODELS:
        p = pd.read_csv(path(CFG, "predictions_dir") / f"{split}_{model}_{fs}.csv")
        assert p["id"].is_unique and sorted(p["id"]) == sorted(test)
        assert p["pred"].notna().all()


def test_scaler_fit_on_training_data_only(deeploc):
    """The saved scaler means must equal the mean of the TRAINING features of that split
    (and not the test features), and must differ between splits (new pipeline per split)."""
    for fs in CFG["feature_sets"]:
        X = step4.load_features(CFG, "deeploc", fs, "logreg")
        means = {}
        for split in SPLITS:
            audit = json.loads((path(CFG, "audit_dir") / f"{split}_logreg_{fs}.json").read_text())
            train, test = load_split(CFG, split)
            m = np.array(audit["scaler_mean"])
            assert audit["n_samples_seen"] == len(train)
            assert np.allclose(m, X.loc[train].mean().to_numpy(), rtol=1e-4, atol=1e-6)
            assert not np.allclose(m, X.loc[test].mean().to_numpy(), rtol=1e-4, atol=1e-6)
            assert audit["train_ids_hash"] == step4.ids_hash(train)
            means[split] = m
        vals = list(means.values())
        assert all(not np.allclose(vals[0], v) for v in vals[1:]), "scaler means identical across splits"


def test_identity_higher_for_random_splits():
    s = pd.read_csv(path(CFG, "results_dir") / "identity_summary.csv")
    s["type"] = s["split"].map(split_type)
    by = s.groupby("type")["mean"].mean()
    assert by["random"] > by["simaware"]


def test_homology_nn_gap_positive():
    g = pd.read_csv(path(CFG, "results_dir") / "leakage_gap_table.csv")
    row = g[(g.model == "homology_nn") & (g.metric == "accuracy")].iloc[0]
    assert row["gap"] > 0


def test_no_nan_in_gap_table():
    g = pd.read_csv(path(CFG, "results_dir") / "leakage_gap_table.csv")
    assert len(g) == 5 * 3  # 5 model/feature combinations x 3 metrics
    assert g[["random_mean", "random_std", "simaware_mean", "simaware_std", "gap", "gap_std"]].notna().all().all()


def test_hpa_evaluated_once_on_four_classes():
    h = pd.read_csv(path(CFG, "results_dir") / "hpa_results.csv")
    assert len(h) == 5
    hpa = load_clean(CFG, "hpa")
    assert "Extracellular" not in set(hpa["label"])
    assert set(hpa["label"]) <= set(CFG["compartments"])
