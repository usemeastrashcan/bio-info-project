"""Step 6: one external check on the independent Human Protein Atlas (HPA) test set.

- Final models are trained ONCE on the entire clean DeepLoc set (all 5 partitions).
  Hyperparameters are re-selected by inner CV on that training set only. HPA is never
  used for any choice; it is predicted exactly once.
- HPA has no Extracellular proteins, so scores are computed on the 4 classes present.
  Models still predict 5 classes; predicting "Extracellular" for an HPA protein is an error.
  Macro-F1 is averaged over the 4 present classes.
- MMseqs2: HPA proteins vs the whole DeepLoc training set (same settings as step 3),
  used for the identity distribution and for the Homology-NN baseline.

Outputs: results/hpa_results.csv, results/identity_hpa.csv, results/hpa_identity_summary.csv,
results/hpa_per_class.csv, results/hpa_identity_bin_accuracy.csv, results/hpa_accuracy_by_length.csv,
results/predictions/hpa_*.csv
"""
import importlib
import json

import numpy as np
import pandas as pd

from common import (best_hits, confusion, identity_summary, load_clean, load_config, metrics_from_cm,
                    path, run_mmseqs_search)

# The step-4 module name starts with a digit, so it is imported with importlib.
step4 = importlib.import_module("04_splits_and_models")
step5 = importlib.import_module("05_metrics_and_plots")


def score(true: pd.Series, pred: np.ndarray, classes: list[str]) -> dict:
    """Accuracy, macro-F1 over the classes present in HPA, MCC, and per-class F1."""
    yt, yp = step5.encode(true, classes), step5.encode(pd.Series(pred), classes)
    present = np.unique(yt)
    m = metrics_from_cm(confusion(yt, yp, len(classes)), present)
    return m


def main() -> None:
    cfg = load_config()
    res, pred_dir, hp_dir = path(cfg, "results_dir"), path(cfg, "predictions_dir"), path(cfg, "hyperparams_dir")
    classes = cfg["compartments"]
    deeploc, hpa = load_clean(cfg, "deeploc"), load_clean(cfg, "hpa")
    labels = deeploc.set_index("id")["label"]
    train = deeploc["id"].tolist()
    test = hpa["id"].tolist()
    hpa_true = hpa.set_index("id")["label"]
    print(f"Training set: all clean DeepLoc ({len(train)}); external test: HPA ({len(test)}), "
          f"classes present: {hpa_true.value_counts().to_dict()}")

    # --- identity of HPA proteins to the training set
    ident_file = res / "identity_hpa.csv"
    if ident_file.exists():
        ident = pd.read_csv(ident_file, dtype={"test_id": str, "best_target": str})
    else:
        hits = run_mmseqs_search(cfg, hpa, deeploc, "hpa", path(cfg, "logs_dir") / "mmseqs_commands.log")
        ident = best_hits(hits, test)
        ident.to_csv(ident_file, index=False)
    s = identity_summary(ident, cfg)
    pd.DataFrame([{"set": "HPA vs all DeepLoc", **s}]).to_csv(res / "hpa_identity_summary.csv", index=False)
    print(f"HPA identity: mean {s['mean']:.3f}, median {s['median']:.3f}, max {s['max']:.3f}, no hit {s['n_no_hit']}; "
          f">30%: {int(round(s['frac_gt_30'] * len(test)))}, >50%: {int(round(s['frac_gt_50'] * len(test)))}, "
          f">90%: {int(round(s['frac_gt_90'] * len(test)))} of {len(test)}")

    # --- predictions (Homology-NN + learned models), each made exactly once
    all_labels = pd.concat([labels, hpa_true])  # lets save_predictions look up true HPA labels
    predictions = {("homology_nn", "none"): step4.homology_nn(labels, train, ident)}
    seed = cfg["models"]["rf"]["partition_seed"]
    for fs in cfg["feature_sets"]:
        for model in ["logreg", "rf"]:
            X = pd.concat([step4.load_features(cfg, "deeploc", fs, model), step4.load_features(cfg, "hpa", fs, model)])
            name = f"hpa_{model}_{fs}"
            if (pred_dir / f"{name}.csv").exists() and (hp_dir / f"{name}.json").exists():
                predictions[(model, fs)] = pd.read_csv(pred_dir / f"{name}.csv")["pred"].to_numpy()
                print(f"  {model}/{fs}: done earlier, loaded")
                continue
            pred, info, _ = step4.fit_and_predict(cfg, model, fs, X, all_labels, train, test, seed)
            (hp_dir / f"{name}.json").write_text(json.dumps(info, indent=1))
            predictions[(model, fs)] = pred
            print(f"  {model}/{fs}: chosen {info['best_params']} (inner CV on DeepLoc), fit {info['fit_seconds']:.0f}s")

    rows, per_class, bin_rows, len_rows = [], [], [], []
    # Length groups describe a dataset shift (HPA sequences are much shorter than DeepLoc's); analysis only
    length_bin = pd.cut(hpa.set_index("id").loc[test, "sequence"].str.len(), cfg["hpa_length_bins"]).astype(str).to_numpy()
    bins = step5.assign_bins(ident["fident"], cfg).to_numpy()
    for (model, fs), pred in predictions.items():
        step4.save_predictions(cfg, f"hpa_{model}_{fs}", test, all_labels, pred, ident)
        m = score(hpa_true.loc[test], pred, classes)
        rows.append({"model": model, "feature_set": step5.FEATURE_NAMES[fs], "n_test": len(test),
                     "accuracy": m["accuracy"], "macro_f1_4_classes": m["macro_f1"], "mcc": m["mcc"],
                     "n_predicted_extracellular": int((pred == "Extracellular").sum())})
        for i, c in enumerate(classes):
            per_class.append({"model": model, "feature_set": step5.FEATURE_NAMES[fs], "compartment": c,
                              "f1": m["per_class_f1"][i], "precision": m["per_class_precision"][i],
                              "recall": m["per_class_recall"][i], "n_true": int((hpa_true == c).sum())})
        correct = pred == hpa_true.loc[test].to_numpy()
        for lbl in pd.unique(length_bin):
            mask = length_bin == lbl
            len_rows.append({"model": model, "feature_set": step5.FEATURE_NAMES[fs], "length_bin": lbl,
                             "n_proteins": int(mask.sum()), "accuracy": correct[mask].mean(),
                             "frac_predicted_extracellular": float((pred[mask] == "Extracellular").mean())})
        for lbl in cfg["identity_bins"]["labels"]:
            mask = bins == lbl
            bin_rows.append({"model": model, "feature_set": step5.FEATURE_NAMES[fs], "identity_bin": lbl,
                             "n_proteins": int(mask.sum()), "low_n": int(mask.sum()) < cfg["identity_bins"]["low_n"],
                             "accuracy": correct[mask].mean() if mask.any() else np.nan})

    out = pd.DataFrame(rows)
    out.to_csv(res / "hpa_results.csv", index=False)
    pd.DataFrame(per_class).to_csv(res / "hpa_per_class.csv", index=False)
    pd.DataFrame(bin_rows).to_csv(res / "hpa_identity_bin_accuracy.csv", index=False)
    lengths = pd.DataFrame(len_rows)
    lengths.to_csv(res / "hpa_accuracy_by_length.csv", index=False)
    print("\nHPA accuracy by sequence length (describes the length shift; not used for any choice):")
    print(lengths.pivot_table(index=["model", "feature_set"], columns="length_bin", values="accuracy").round(3).to_string())
    print("\nHPA RESULTS (4 classes present; trained once on all DeepLoc, no tuning on HPA):")
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
