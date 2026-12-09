"""Step 5: metrics, leakage gap, identity-bin analysis and all figures.

Reads results/predictions/*.csv (step 4) and results/identity_*.csv (step 3).

Outputs (results/):
  metrics_per_split.csv        accuracy, macro-F1, MCC (+ per-class F1/precision/recall) per split
  leakage_gap_table.csv        random vs similarity-aware mean +- std, gap, gap std, bootstrap 95% CI
  per_compartment_f1.csv       per-class F1 mean +- std per split type
  per_class_precision_recall.csv  supplementary per-class precision and recall
  identity_bin_accuracy.csv    accuracy (and macro-F1 for n >= 30) per identity bin
Figures (figures/):
  identity_bin_plot.png (+ identity_bin_plot_<features>.png), leakage_gap_bars.png,
  scores_random_vs_simaware.png, identity_distribution.png, confusion_<type>_<model>_<features>.png
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from common import (confusion, load_config, metrics_from_cm, path, split_names, split_type)

METRICS = ["accuracy", "macro_f1", "mcc"]
METRIC_NAMES = {"accuracy": "Accuracy", "macro_f1": "Macro-F1", "mcc": "MCC"}
# (model, feature_set) combinations; the homology baseline uses no learned features
COMBOS = [("homology_nn", "none"), ("logreg", "aac_dpc"), ("rf", "aac_dpc"), ("logreg", "esm2"), ("rf", "esm2")]
MODEL_NAMES = {"homology_nn": "Homology-NN", "logreg": "LogReg", "rf": "RandomForest"}
FEATURE_NAMES = {"none": "none (MMseqs2)", "aac_dpc": "AAC+DPC", "esm2": "ESM-2"}
TYPE_NAMES = {"random": "Random split", "simaware": "Similarity-aware split (partitions)"}
COLORS = {"homology_nn": "#C44E52", "logreg": "#4C72B0", "rf": "#55A868"}


def combo_label(model: str, fs: str) -> str:
    """Readable name such as 'RandomForest (AAC+DPC)'."""
    return MODEL_NAMES[model] if fs == "none" else f"{MODEL_NAMES[model]} ({FEATURE_NAMES[fs]})"


def load_predictions(cfg: dict) -> pd.DataFrame:
    """All prediction files in one long table with split / model / feature columns."""
    frames = []
    for split in split_names(cfg):
        for model, fs in COMBOS:
            f = path(cfg, "predictions_dir") / f"{split}_{model}_{fs}.csv"
            frames.append(pd.read_csv(f).assign(split=split, split_type=split_type(split), model=model, feature_set=fs))
    return pd.concat(frames, ignore_index=True)


def encode(series: pd.Series, classes: list[str]) -> np.ndarray:
    """Class names -> integer indices in the configured order."""
    return series.map({c: i for i, c in enumerate(classes)}).to_numpy()


def per_split_metrics(preds: pd.DataFrame, classes: list[str]) -> pd.DataFrame:
    """One row per (split, model, features) with the overall and per-class metrics."""
    rows = []
    for (split, model, fs), g in preds.groupby(["split", "model", "feature_set"]):
        m = metrics_from_cm(confusion(encode(g["true"], classes), encode(g["pred"], classes), len(classes)))
        row = {"split": split, "split_type": split_type(split), "model": model, "feature_set": fs,
               "n_test": len(g), **{k: m[k] for k in METRICS}}
        for i, c in enumerate(classes):
            row[f"f1_{c}"], row[f"precision_{c}"], row[f"recall_{c}"] = (
                m["per_class_f1"][i], m["per_class_precision"][i], m["per_class_recall"][i])
        rows.append(row)
    return pd.DataFrame(rows)


def bootstrap_gaps(preds: pd.DataFrame, classes: list[str], cfg: dict) -> pd.DataFrame:
    """Bootstrap 95% CI of the gap: resample test proteins within every split, recompute the
    per-split metric, average per split type and take the difference. Captures test-set
    sampling noise only (models are not retrained)."""
    B, k = cfg["metrics"]["bootstrap_iterations"], len(classes)
    rng = np.random.default_rng(cfg["metrics"]["bootstrap_seed"])
    rows = []
    for (model, fs), g in preds.groupby(["model", "feature_set"]):
        per_type = {"random": [], "simaware": []}
        for split, s in g.groupby("split"):
            yt, yp = encode(s["true"], classes), encode(s["pred"], classes)
            idx = rng.integers(0, len(s), size=(B, len(s)))          # B resamples of the test set
            # one confusion matrix per resample, all built in a single bincount call
            codes = yt[idx] * k + yp[idx] + (np.arange(B)[:, None] * k * k)
            cms = np.bincount(codes.ravel(), minlength=B * k * k).reshape(B, k, k)
            per_type[split_type(split)].append([[metrics_from_cm(cm)[m] for m in METRICS] for cm in cms])
        # shape (splits, B, metrics) -> mean over splits -> (B, metrics)
        gap = np.mean(per_type["random"], axis=0) - np.mean(per_type["simaware"], axis=0)
        for j, m in enumerate(METRICS):
            rows.append({"model": model, "feature_set": fs, "metric": m,
                         "gap_ci95_low": np.percentile(gap[:, j], 2.5), "gap_ci95_high": np.percentile(gap[:, j], 97.5)})
    return pd.DataFrame(rows)


def leakage_gap_table(ms: pd.DataFrame, boot: pd.DataFrame) -> pd.DataFrame:
    """Mean +- std per split type and the gap (random - similarity-aware) with propagated std."""
    rows = []
    for model, fs in COMBOS:
        g = ms[(ms.model == model) & (ms.feature_set == fs)]
        for m in METRICS:
            r, s = g.loc[g.split_type == "random", m], g.loc[g.split_type == "simaware", m]
            rows.append({"model": model, "feature_set": FEATURE_NAMES[fs], "metric": m,
                         "random_mean": r.mean(), "random_std": r.std(ddof=1),
                         "simaware_mean": s.mean(), "simaware_std": s.std(ddof=1),
                         "gap": r.mean() - s.mean(),
                         # error propagation for a difference of two independent means' spreads
                         "gap_std": np.sqrt(r.var(ddof=1) + s.var(ddof=1)),
                         "relative_gap_pct": 100 * (r.mean() - s.mean()) / r.mean()})
    table = pd.DataFrame(rows)
    boot = boot.assign(feature_set=boot["feature_set"].map(FEATURE_NAMES))
    return table.merge(boot, on=["model", "feature_set", "metric"], how="left")


def per_class_tables(ms: pd.DataFrame, classes: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-compartment F1 (main) and precision/recall (supplementary), mean +- std per split type."""
    long = ms.melt(id_vars=["split", "split_type", "model", "feature_set"],
                   value_vars=[f"{p}_{c}" for p in ["f1", "precision", "recall"] for c in classes])
    long[["kind", "compartment"]] = long["variable"].str.split("_", n=1, expand=True)
    agg = (long.groupby(["model", "feature_set", "split_type", "kind", "compartment"])["value"]
               .agg(mean="mean", std="std").reset_index())
    agg["feature_set"] = agg["feature_set"].map(FEATURE_NAMES)
    return agg[agg.kind == "f1"].drop(columns="kind"), agg[agg.kind != "f1"]


def assign_bins(identity: pd.Series, cfg: dict) -> pd.Series:
    """Identity -> bin label. Bins are left-closed; 'no hit' (NaN) goes into the lowest bin."""
    b = cfg["identity_bins"]
    binned = pd.cut(identity.fillna(0.0), bins=b["edges"], labels=b["labels"], right=False)
    return binned.astype(str)


def identity_bin_table(preds: pd.DataFrame, classes: list[str], cfg: dict) -> pd.DataFrame:
    """Accuracy per identity bin, pooling test proteins from all splits of the same type."""
    low_n = cfg["identity_bins"]["low_n"]
    preds = preds.assign(bin=assign_bins(preds["best_identity"], cfg))
    rows = []
    # an extra "no hit" group (a subset of the lowest bin) is reported separately
    groups = [(lbl, preds["bin"] == lbl) for lbl in cfg["identity_bins"]["labels"]]
    groups.append(("no hit (subset of lowest bin)", preds["no_hit"]))
    for (stype, model, fs), g in preds.groupby(["split_type", "model", "feature_set"]):
        for lbl, mask in groups:
            s = g[mask.loc[g.index]]
            row = {"split_type": stype, "model": model, "feature_set": FEATURE_NAMES[fs], "identity_bin": lbl,
                   "n_proteins": len(s), "n_splits_pooled": g["split"].nunique(), "low_n": len(s) < low_n,
                   "accuracy": (s["true"] == s["pred"]).mean() if len(s) else np.nan, "macro_f1": np.nan}
            if len(s) >= low_n:
                yt, yp = encode(s["true"], classes), encode(s["pred"], classes)
                present = np.unique(yt)  # average F1 only over classes that occur in this bin
                row["macro_f1"] = metrics_from_cm(confusion(yt, yp, len(classes)), present)["macro_f1"]
            rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------
def plot_identity_bins(tab: pd.DataFrame, cfg: dict, feature_sets: list[str], out) -> None:
    """Accuracy vs identity bin; one panel per split type (columns) and feature set (rows)."""
    labels = cfg["identity_bins"]["labels"]
    fig, axes = plt.subplots(len(feature_sets), 2, figsize=(12, 4.6 * len(feature_sets)), squeeze=False, sharey=True)
    for r, fs in enumerate(feature_sets):
        for c, stype in enumerate(["random", "simaware"]):
            ax = axes[r, c]
            sub = tab[(tab.split_type == stype) & tab.identity_bin.isin(labels)]
            for model, mfs in [("homology_nn", "none"), ("logreg", fs), ("rf", fs)]:
                d = sub[(sub.model == model) & (sub.feature_set == FEATURE_NAMES[mfs])].set_index("identity_bin").reindex(labels)
                x = np.arange(len(labels))
                ax.plot(x, d["accuracy"], "-", color=COLORS[model], label=combo_label(model, mfs))
                ok = ~d["low_n"].astype(bool).to_numpy()
                ax.plot(x[ok], d["accuracy"][ok], "o", color=COLORS[model])
                # low-n bins: hollow marker + asterisk so they are visible but clearly flagged
                ax.plot(x[~ok], d["accuracy"][~ok], "o", mfc="white", color=COLORS[model])
                for xi, yi in zip(x[~ok], d["accuracy"][~ok]):
                    if np.isfinite(yi):
                        ax.annotate("*", (xi, yi), textcoords="offset points", xytext=(5, 2), color=COLORS[model])
            n = sub[sub.model == "homology_nn"].set_index("identity_bin").reindex(labels)["n_proteins"]
            ax.set_xticks(np.arange(len(labels)), [f"{l}\nn={int(v)}" for l, v in zip(labels, n.fillna(0))])
            ax.set_ylim(0, 1.02)
            ax.grid(alpha=0.3)
            ax.set_title(f"{TYPE_NAMES[stype]} - {FEATURE_NAMES[fs]}")
            ax.set_xlabel("Identity of the test protein to its closest training protein (MMseqs2)")
            if c == 0:
                ax.set_ylabel("Accuracy")
            ax.legend(fontsize=8, loc="lower right")
    fig.suptitle(f"Accuracy by identity bin (pooled over 5 splits; hollow marker + * = fewer than "
                 f"{cfg['identity_bins']['low_n']} proteins). Bins are left-closed; 'no hit' is in the lowest bin.",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_gap_bars(gap: pd.DataFrame, out) -> None:
    """Leakage gap per model/feature set with +- gap_std error bars, one panel per metric."""
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), sharey=True)
    for ax, m in zip(axes, METRICS):
        d = gap[gap.metric == m]
        names = [combo_label(r.model, {v: k for k, v in FEATURE_NAMES.items()}[r.feature_set]) for r in d.itertuples()]
        bars = ax.bar(range(len(d)), d["gap"], yerr=d["gap_std"], capsize=4,
                      color=[COLORS[mo] for mo in d["model"]])
        ax.bar_label(bars, fmt="%.3f", fontsize=8, padding=6)
        ax.set_xticks(range(len(d)), names, rotation=30, ha="right", fontsize=8)
        ax.axhline(0, color="black", lw=0.8)
        ax.margins(y=0.15)  # head-room so the value labels do not touch the title
        ax.set_title(f"Leakage gap in {METRIC_NAMES[m]}")
        ax.grid(axis="y", alpha=0.3)
    axes[0].set_ylabel("Random-split score minus similarity-aware score")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_scores(gap: pd.DataFrame, out) -> None:
    """Side-by-side bars of random vs similarity-aware scores (mean +- std)."""
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), sharey=True)
    for ax, m in zip(axes, METRICS):
        d = gap[gap.metric == m].reset_index(drop=True)
        x = np.arange(len(d))
        ax.bar(x - 0.2, d["random_mean"], 0.4, yerr=d["random_std"], capsize=3, label="Random split", color="#DD8452")
        ax.bar(x + 0.2, d["simaware_mean"], 0.4, yerr=d["simaware_std"], capsize=3, label="Similarity-aware", color="#4C72B0")
        names = [combo_label(r.model, {v: k for k, v in FEATURE_NAMES.items()}[r.feature_set]) for r in d.itertuples()]
        ax.set_xticks(x, names, rotation=30, ha="right", fontsize=8)
        ax.set_title(METRIC_NAMES[m])
        ax.set_ylim(0, 1)
        ax.grid(axis="y", alpha=0.3)
    axes[0].legend()
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_identity_distribution(cfg: dict, out) -> None:
    """Histogram + ECDF of the best-hit identity for random vs similarity-aware test sets."""
    res = path(cfg, "results_dir")
    frames = [pd.read_csv(res / f"identity_{s}.csv").assign(split=s, split_type=split_type(s)) for s in split_names(cfg)]
    ident = pd.concat(frames)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.5))
    for stype, color in [("random", "#DD8452"), ("simaware", "#4C72B0")]:
        d = ident[ident.split_type == stype]
        nohit = d["no_hit"].mean()
        a1.hist(d["fident"].dropna() * 100, bins=50, range=(0, 100), alpha=0.55, color=color,
                label=f"{TYPE_NAMES[stype]} (no hit: {nohit:.1%})", density=True)
        for s, ds in d.groupby("split"):
            # ECDF over ALL test proteins; "no hit" counts as 0% identity
            v = np.sort(ds["fident"].fillna(0).to_numpy() * 100)
            a2.plot(v, np.arange(1, len(v) + 1) / len(v), color=color, alpha=0.8, lw=1,
                    label=TYPE_NAMES[stype] if s.endswith(("seed0", "_0")) else None)
    for thr in cfg["identity_bins"]["thresholds_report"]:
        a2.axvline(thr * 100, color="grey", ls=":", lw=0.8)
    a1.set(xlabel="Best-hit identity to training set (%)", ylabel="Density", title="Distribution of best-hit identity (pooled)")
    a2.set(xlabel="Best-hit identity to training set (%) ('no hit' = 0)", ylabel="Fraction of test proteins <= x",
           title="ECDF, one line per split")
    a1.legend(fontsize=8)
    a2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_confusion(preds: pd.DataFrame, ms: pd.DataFrame, classes: list[str], fig_dir) -> list[str]:
    """Row-normalised confusion matrix of the best learned model (by mean macro-F1) per split type."""
    files = []
    learned = ms[ms.model != "homology_nn"]
    for stype in ["random", "simaware"]:
        best = learned[learned.split_type == stype].groupby(["model", "feature_set"])["macro_f1"].mean().idxmax()
        g = preds[(preds.split_type == stype) & (preds.model == best[0]) & (preds.feature_set == best[1])]
        cm = confusion(encode(g["true"], classes), encode(g["pred"], classes), len(classes)).astype(float)
        cm /= cm.sum(1, keepdims=True)  # each row sums to 1: fraction of a true class predicted as each class
        fig, ax = plt.subplots(figsize=(6.5, 5.5))
        sns.heatmap(cm, annot=True, fmt=".2f", cmap="Blues", vmin=0, vmax=1, xticklabels=classes, yticklabels=classes, ax=ax)
        ax.set(xlabel="Predicted", ylabel="True",
               title=f"{TYPE_NAMES[stype]}\n{combo_label(*best)} (pooled over 5 splits, row-normalised)")
        fig.tight_layout()
        name = f"confusion_{stype}_{best[0]}_{best[1]}.png"
        fig.savefig(fig_dir / name, dpi=150)
        plt.close(fig)
        files.append(name)
    return files


def rf_seed_variability(cfg: dict, classes: list[str]) -> pd.DataFrame:
    """Supplementary: similarity-aware RF scores for every extra seed (same hyperparameters), next to the main seed."""
    seed_dir = path(cfg, "predictions_dir").parent / "predictions_rf_seeds"
    rows = []
    for fs in cfg["feature_sets"]:
        seeds = [cfg["models"]["rf"]["partition_seed"]] + cfg["models"]["rf"].get("partition_extra_seeds", [])
        for seed in seeds:
            per_part = []
            for k in range(cfg["n_partitions"]):
                if seed == cfg["models"]["rf"]["partition_seed"]:
                    f = path(cfg, "predictions_dir") / f"partition_{k}_rf_{fs}.csv"
                else:
                    f = seed_dir / f"partition_{k}_rf_{fs}_seed{seed}.csv"
                if not f.exists():
                    break
                g = pd.read_csv(f)
                per_part.append(metrics_from_cm(confusion(encode(g["true"], classes), encode(g["pred"], classes), len(classes))))
            if len(per_part) == cfg["n_partitions"]:
                rows.append({"feature_set": FEATURE_NAMES[fs], "rf_seed": seed,
                             **{f"simaware_{m}_mean": np.mean([p[m] for p in per_part]) for m in METRICS}})
    return pd.DataFrame(rows)


def main() -> None:
    cfg = load_config()
    res, fig_dir = path(cfg, "results_dir"), path(cfg, "figures_dir")
    classes = cfg["compartments"]
    preds = load_predictions(cfg)
    # every test protein of every split must be predicted exactly once per model
    assert not preds.duplicated(["split", "model", "feature_set", "id"]).any()
    assert preds[["true", "pred"]].notna().all().all(), "missing predictions"

    ms = per_split_metrics(preds, classes)
    assert ms[METRICS].notna().all().all(), "NaN metrics"
    ms.to_csv(res / "metrics_per_split.csv", index=False)

    gap = leakage_gap_table(ms, bootstrap_gaps(preds, classes, cfg))
    gap.to_csv(res / "leakage_gap_table.csv", index=False)
    f1, pr = per_class_tables(ms, classes)
    f1.to_csv(res / "per_compartment_f1.csv", index=False)
    pr.to_csv(res / "per_class_precision_recall.csv", index=False)
    seeds = rf_seed_variability(cfg, classes)
    if len(seeds):
        seeds.to_csv(res / "rf_partition_seed_variability.csv", index=False)
        print("RF seed robustness on similarity-aware splits (mean over 5 partitions per seed):")
        print(seeds.groupby("feature_set")[[f"simaware_{m}_mean" for m in METRICS]].agg(["mean", "std", "min", "max"]).round(4).to_string())
    bins = identity_bin_table(preds, classes, cfg)
    bins.to_csv(res / "identity_bin_accuracy.csv", index=False)

    plot_identity_bins(bins, cfg, cfg["feature_sets"], fig_dir / "identity_bin_plot.png")
    for fs in cfg["feature_sets"]:
        plot_identity_bins(bins, cfg, [fs], fig_dir / f"identity_bin_plot_{fs}.png")
    plot_gap_bars(gap, fig_dir / "leakage_gap_bars.png")
    plot_scores(gap, fig_dir / "scores_random_vs_simaware.png")
    plot_identity_distribution(cfg, fig_dir / "identity_distribution.png")
    cms = plot_confusion(preds, ms, classes, fig_dir)

    pd.set_option("display.width", 200)
    show = gap.copy()
    for c in ["random", "simaware"]:
        show[c] = show[f"{c}_mean"].map("{:.3f}".format) + " ± " + show[f"{c}_std"].map("{:.3f}".format)
    show["gap ± std"] = show["gap"].map("{:+.3f}".format) + " ± " + show["gap_std"].map("{:.3f}".format)
    show["boot 95% CI"] = "[" + show["gap_ci95_low"].map("{:+.3f}".format) + ", " + show["gap_ci95_high"].map("{:+.3f}".format) + "]"
    print("LEAKAGE GAP TABLE (random minus similarity-aware)\n" +
          show[["model", "feature_set", "metric", "random", "simaware", "gap ± std", "boot 95% CI"]].to_string(index=False))
    print("\nIDENTITY BINS (accuracy, n):")
    piv = bins.assign(cell=bins["accuracy"].map("{:.3f}".format) + " (n=" + bins["n_proteins"].astype(str)
                      + np.where(bins["low_n"], "*", "") + ")")
    print(piv.pivot_table(index=["split_type", "model", "feature_set"], columns="identity_bin", values="cell",
                          aggfunc="first").to_string())
    print("\nConfusion matrices:", cms)


if __name__ == "__main__":
    main()
