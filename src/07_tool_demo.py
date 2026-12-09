"""Step 7: demo of the reusable leakage-free split tool on the clean DeepLoc data.

Runs src/make_leakage_free_split.py with the settings in config.yaml (tool_demo) and
compares the test-set identity distribution of its split with a random split
(random_seed0) and the DeepLoc partition split (partition_0..4).
Outputs: results/tool_demo/ (tool outputs), results/tool_demo_summary.csv,
figures/tool_demo_identity.png
"""
import importlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import identity_summary, load_config, n_threads, path

tool = importlib.import_module("make_leakage_free_split")


def main() -> None:
    cfg = load_config()
    res, proc = path(cfg, "results_dir"), path(cfg, "processed_dir")
    t = cfg["tool_demo"]
    out = res / "tool_demo"
    if not (out / "report.json").exists():
        tool.main(["--fasta", str(proc / "deeploc.fasta"), "--labels", str(proc / "deeploc_clean.csv"),
                   "--max-identity", str(t["max_identity"]), "--coverage", str(t["coverage"]),
                   "--test-fraction", str(t["test_fraction"]), "--seed", str(t["seed"]),
                   "--threads", str(n_threads(cfg)), "--sensitivity", str(cfg["mmseqs"]["sensitivity"]),
                   "--outdir", str(out)])

    sets = {"Random split (seed 0)": pd.read_csv(res / "identity_random_seed0.csv"),
            "DeepLoc partitions (pooled 0-4)": pd.concat(pd.read_csv(res / f"identity_partition_{k}.csv")
                                                         for k in range(cfg["n_partitions"])),
            "Tool split (30% clusters)": pd.read_csv(out / "identity_test_vs_train.csv")}
    rows = [{"split": name, **identity_summary(d, cfg)} for name, d in sets.items()]
    summary = pd.DataFrame(rows)
    summary.to_csv(res / "tool_demo_summary.csv", index=False)
    print(summary[["split", "n_test", "n_no_hit", "mean", "median", "max", "frac_gt_30", "frac_gt_50", "frac_gt_90"]]
          .round(3).to_string(index=False))

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for (name, d), color in zip(sets.items(), ["#DD8452", "#4C72B0", "#55A868"]):
        v = np.sort(d["fident"].fillna(0).to_numpy() * 100)  # no hit counted as 0% identity
        ax.plot(v, np.arange(1, len(v) + 1) / len(v), color=color, label=name)
    ax.axvline(30, color="grey", ls=":")
    ax.set(xlabel="Best-hit identity of test protein to training set (%) ('no hit' = 0)",
           ylabel="Fraction of test proteins <= x", title="Leakage-free split tool vs random / partition splits")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path(cfg, "figures_dir") / "tool_demo_identity.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
