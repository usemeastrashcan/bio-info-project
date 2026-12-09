"""Step 3: build the 10 train/test splits and measure train-test sequence identity.

Splits (saved as id lists in data/processed/splits/<split>_{train,test}.txt):
  random_seed0..4 : pooled DeepLoc, stratified-by-label 80/20 split per seed
  partition_0..4  : test = DeepLoc partition k, train = the other four partitions
(The splits are created here, not in step 4, because the identity search needs them first.)

For each split, every test protein is searched against the training proteins
with MMseqs2 (sensitive settings, see config.yaml / README). Its best hit
(highest bit score, ties -> higher identity) is saved to results/identity_<split>.csv.
Summary statistics go to results/identity_summary.csv. Exact duplicate
sequences across train and test are counted in results/exact_duplicates.csv.
"""
import pandas as pd
from sklearn.model_selection import train_test_split

from common import (best_hits, identity_summary, load_clean, load_config, load_split,
                    path, run_mmseqs_search, split_names)


def make_splits(cfg: dict, df: pd.DataFrame) -> None:
    """Create and save all 10 splits (deterministic, so re-running gives identical files)."""
    out = path(cfg, "splits_dir")
    for seed in cfg["seeds"]:
        # stratify=label keeps the class proportions equal in train and test
        train, test = train_test_split(df["id"], test_size=cfg["test_fraction"],
                                       stratify=df["label"], random_state=seed)
        save_split(out, f"random_seed{seed}", sorted(train), sorted(test))
    for k in range(cfg["n_partitions"]):
        test = df.loc[df["partition"] == k, "id"]
        train = df.loc[df["partition"] != k, "id"]
        save_split(out, f"partition_{k}", sorted(train), sorted(test))


def save_split(out_dir, name: str, train: list, test: list) -> None:
    """Write the id lists of one split after checking that train and test are disjoint."""
    assert not set(train) & set(test), f"{name}: train and test overlap"
    (out_dir / f"{name}_train.txt").write_text("\n".join(train) + "\n")
    (out_dir / f"{name}_test.txt").write_text("\n".join(test) + "\n")
    print(f"  {name}: {len(train)} train / {len(test)} test")


def main() -> None:
    cfg = load_config()
    res_dir, log_file = path(cfg, "results_dir"), path(cfg, "logs_dir") / "mmseqs_commands.log"
    df = load_clean(cfg, "deeploc")
    seq_of = df.set_index("id")["sequence"]
    print("Creating splits:")
    make_splits(cfg, df)

    summaries, dups = [], []
    for split in split_names(cfg):
        train, test = load_split(cfg, split)
        out = res_dir / f"identity_{split}.csv"
        if out.exists():
            print(f"  {split}: {out.name} exists, skipping search")
            ident = pd.read_csv(out)
        else:
            hits = run_mmseqs_search(cfg, df.set_index("id").loc[test].reset_index(),
                                     df.set_index("id").loc[train].reset_index(), split, log_file)
            ident = best_hits(hits, test)
            ident.to_csv(out, index=False)
        s = identity_summary(ident, cfg)
        summaries.append({"split": split, **s})
        print(f"  {split}: mean best identity {s['mean']:.3f}, median {s['median']:.3f}, "
              f"max {s['max']:.3f}, no hit {s['n_no_hit']}, "
              f">30% {s['frac_gt_30']:.1%}, >50% {s['frac_gt_50']:.1%}, >90% {s['frac_gt_90']:.1%}")

        # Identical sequences on both sides of the split (the most extreme form of leakage)
        shared = set(seq_of.loc[train]) & set(seq_of.loc[test])
        dups.append({"split": split, "test_with_identical_train_sequence":
                     int(seq_of.loc[test].isin(shared).sum())})

    summary = pd.DataFrame(summaries)
    summary.to_csv(res_dir / "identity_summary.csv", index=False)
    pd.DataFrame(dups).to_csv(res_dir / "exact_duplicates.csv", index=False)
    print("\nExact duplicate sequences across train/test:", {d["split"]: d["test_with_identical_train_sequence"] for d in dups})
    by_type = summary.assign(type=summary["split"].str.split("_").str[0]).groupby("type")[
        ["mean", "median", "max", "frac_gt_30", "frac_gt_50", "frac_gt_90", "n_no_hit"]].mean()
    print("\nAverage over the 5 splits of each type:\n" + by_type.round(3).to_string())


if __name__ == "__main__":
    main()
