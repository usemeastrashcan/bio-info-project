"""Step 1: verify the raw data, filter it, and write clean tables + FASTA files.

Outputs (data/processed/):
  deeploc_clean.csv   id, sequence, label, partition
  hpa_clean.csv       id, sequence, label, partition (blank)
  removal_log.csv     one row per removed protein with its reason
  removal_summary.csv counts per dataset x reason x class (x partition)
  deeploc.fasta, hpa.fasta
  data_facts_check.csv  every "known fact" from the brief vs. what the code found
Figures: figures/class_distribution_{deeploc,hpa}.png
"""
import matplotlib

matplotlib.use("Agg")  # draw plots to files, no screen needed
import matplotlib.pyplot as plt
import pandas as pd

from common import load_config, path, write_fasta

# Removal reasons, applied in this order; a protein gets the first reason that applies.
REASONS = ["multi-label", "no label", "other class", "too short", "non-standard residue"]


def load_raw(cfg: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read both raw CSV files exactly as downloaded."""
    raw = path(cfg, "raw_dir")
    files = cfg["data"]["files"]
    deeploc = pd.read_csv(raw / files["deeploc"]["filename"], index_col=0)  # first column = unnamed index
    hpa = pd.read_csv(raw / files["hpa"]["filename"])
    return deeploc, hpa


def standardise(df: pd.DataFrame, id_col: str, seq_col: str, label_cols: list[str],
                partition_col: str | None) -> pd.DataFrame:
    """Bring a raw table into a common shape: id, sequence, partition, n_labels, label_raw."""
    flags = df[label_cols].astype(float)
    out = pd.DataFrame({"id": df[id_col].astype(str), "sequence": df[seq_col].astype(str)})
    out["partition"] = df[partition_col].astype("Int64") if partition_col else pd.NA
    out["n_labels"] = (flags > 0.5).sum(axis=1).to_numpy()
    # For single-label rows, the label is the name of the one column that is set.
    out["label_raw"] = flags.idxmax(axis=1).where(out["n_labels"] == 1, None).to_numpy()
    # Keep the full label list for multi-label rows (useful in the removal log).
    out["all_labels"] = flags.apply(lambda r: ";".join(c for c in label_cols if r[c] > 0.5), axis=1).to_numpy()
    return out


def removal_reason(row, keep: set, min_len: int, standard: set) -> str | None:
    """Return why a protein is removed, or None if it is kept."""
    if row.n_labels > 1:
        return "multi-label"
    if row.n_labels == 0:
        return "no label"
    if row.label_raw not in keep:
        return "other class"
    if len(row.sequence) < min_len:
        return "too short"
    if set(row.sequence) - standard:
        return "non-standard residue"
    return None


def check_facts(cfg: dict, deeploc: pd.DataFrame, hpa: pd.DataFrame,
                d_std: pd.DataFrame, h_std: pd.DataFrame) -> pd.DataFrame:
    """Compare every fact stated in the brief with what we observe in the files."""
    exp = cfg["expected_facts"]
    std = set(cfg["filters"]["standard_aa"])
    nonstd = lambda s: bool(set(s) - std)
    single = d_std[d_std.n_labels == 1]
    rows = [
        ("deeploc_rows", exp["deeploc_rows"], len(deeploc)),
        ("deeploc_columns", "ACC,Kingdom,Partition,Membrane,+10 compartments,Sequence", ",".join(deeploc.columns)),
        ("deeploc_partition_sizes", exp["deeploc_partition_sizes"],
         {int(k): int(v) for k, v in deeploc["Partition"].value_counts().sort_index().items()}),
        ("deeploc_single_label", exp["deeploc_single_label"], len(single)),
        ("deeploc_single_label_counts", exp["deeploc_single_label_counts"],
         {k: int(v) for k, v in single["label_raw"].value_counts().items()}),
        ("deeploc_duplicate_acc", 0, int(deeploc["ACC"].duplicated().sum())),
        ("deeploc_missing_values", 0, int(deeploc.isna().sum().sum())),
        ("deeploc_shorter_than_30", 0, int((deeploc["Sequence"].str.len() < 30).sum())),
        ("deeploc_nonstandard", exp["deeploc_nonstandard"], int(deeploc["Sequence"].map(nonstd).sum())),
        ("deeploc_min_len", exp["deeploc_min_len"], int(deeploc["Sequence"].str.len().min())),
        ("deeploc_max_len", exp["deeploc_max_len"], int(deeploc["Sequence"].str.len().max())),
        ("deeploc_membrane_values_(0/1_flag_not_a_compartment)", [0.0, 1.0], sorted(deeploc["Membrane"].unique().tolist())),
        ("hpa_rows", exp["hpa_rows"], len(hpa)),
        ("hpa_columns", "sid,8 compartments,Lengths,fasta", ",".join(hpa.columns)),
        ("hpa_has_extracellular_or_plastid", False, bool({"Extracellular", "Plastid"} & set(hpa.columns))),
        ("hpa_single_label", exp["hpa_single_label"], int((h_std.n_labels == 1).sum())),
        ("hpa_shorter_than_30", exp["hpa_short"], int((hpa["fasta"].str.len() < 30).sum())),
        ("hpa_nonstandard", exp["hpa_nonstandard"], int(hpa["fasta"].map(nonstd).sum())),
        ("hpa_lengths_column_matches_sequence", True, bool((hpa["Lengths"] == hpa["fasta"].str.len()).all())),
    ]
    table = pd.DataFrame(rows, columns=["fact", "expected", "observed"])
    table["matches"] = [str(e) == str(o) if not isinstance(e, str) or "," not in e else None
                        for e, o in zip(table.expected, table.observed)]
    return table


def class_plot(df: pd.DataFrame, classes: list[str], title: str, out) -> None:
    """Bar chart of how many proteins each class has."""
    counts = df["label"].value_counts().reindex(classes, fill_value=0)
    fig, ax = plt.subplots(figsize=(7, 4))
    bars = ax.bar(counts.index, counts.values, color="#4C72B0")
    ax.bar_label(bars)
    ax.set_ylabel("Number of proteins")
    ax.set_title(title)
    plt.setp(ax.get_xticklabels(), rotation=20, ha="right")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def main() -> None:
    cfg = load_config()
    out_dir, fig_dir = path(cfg, "processed_dir"), path(cfg, "figures_dir")
    keep = cfg["compartments"]
    min_len, standard = cfg["filters"]["min_length"], set(cfg["filters"]["standard_aa"])

    deeploc, hpa = load_raw(cfg)
    print(f"DeepLoc raw: shape {deeploc.shape}\n  columns: {list(deeploc.columns)}")
    print(f"HPA raw:     shape {hpa.shape}\n  columns: {list(hpa.columns)}")

    hpa_label_cols = [c for c in hpa.columns if c not in ("sid", "Lengths", "fasta")]
    d_std = standardise(deeploc, "ACC", "Sequence", cfg["all_compartments"], "Partition")
    h_std = standardise(hpa, "sid", "fasta", hpa_label_cols, None)

    print("\nDeepLoc partition sizes:", deeploc["Partition"].value_counts().sort_index().to_dict())
    print("DeepLoc labels-per-protein:", d_std["n_labels"].value_counts().sort_index().to_dict())
    print("HPA labels-per-protein:    ", h_std["n_labels"].value_counts().sort_index().to_dict())
    bad = d_std[d_std["sequence"].map(lambda s: bool(set(s) - standard))]
    print(f"DeepLoc sequences with non-standard residues: {len(bad)}; characters seen:",
          sorted(set("".join(bad["sequence"])) - standard))

    facts = check_facts(cfg, deeploc, hpa, d_std, h_std)
    facts.to_csv(out_dir / "data_facts_check.csv", index=False)
    print("\nFact check (expected vs observed):")
    for r in facts.itertuples():
        flag = {True: "OK      ", False: "MISMATCH", None: "INFO    "}[r.matches]
        print(f"  [{flag}] {r.fact}: expected={r.expected} observed={r.observed}")

    removed_all, summaries = [], []
    for name, std in [("deeploc", d_std), ("hpa", h_std)]:
        std = std.copy()
        std["reason"] = [removal_reason(r, set(keep), min_len, standard) for r in std.itertuples()]
        removed = std[std["reason"].notna()].assign(dataset=name, length=lambda d: d["sequence"].str.len())
        removed_all.append(removed[["dataset", "id", "reason", "all_labels", "partition", "length"]])
        clean = std[std["reason"].isna()].rename(columns={"label_raw": "label"})
        clean = clean[["id", "sequence", "label", "partition"]].reset_index(drop=True)
        clean.to_csv(out_dir / f"{name}_clean.csv", index=False)
        write_fasta(clean["id"], clean["sequence"], out_dir / f"{name}.fasta")

        print(f"\n{name}: kept {len(clean)} of {len(std)} proteins")
        print("  removals by reason:", removed["reason"].value_counts().reindex(REASONS, fill_value=0).to_dict())
        # Per-class counts of removals that happened AFTER the class filter (too short / non-standard)
        late = removed[removed["reason"].isin(["too short", "non-standard residue"])]
        if len(late):
            print("  too-short/non-standard removals by class:",
                  late.groupby(["reason", "all_labels"]).size().to_dict())
            if name == "deeploc":
                print("  ... by partition:", late.groupby(["reason", "partition"]).size().to_dict())
        print("  kept per class:", clean["label"].value_counts().reindex(keep, fill_value=0).to_dict())
        if name == "deeploc":
            print("  kept per partition:", {int(k): int(v) for k, v in clean["partition"].value_counts().sort_index().items()})
        summaries.append(removed.groupby(["dataset", "reason", "all_labels", "partition"], dropna=False)
                                .size().rename("n").reset_index())
        title = f"{name.upper()} after filtering (n={len(clean)})"
        class_plot(clean, keep, title, fig_dir / f"class_distribution_{name}.png")

    pd.concat(removed_all).to_csv(out_dir / "removal_log.csv", index=False)
    pd.concat(summaries).to_csv(out_dir / "removal_summary.csv", index=False)

    # Exact duplicate sequences inside the clean DeepLoc set (relevant for leakage).
    d_clean = pd.read_csv(out_dir / "deeploc_clean.csv")
    dup = d_clean[d_clean["sequence"].duplicated(keep=False)]
    print(f"\nDeepLoc clean: {len(dup)} proteins share an identical sequence with another protein "
          f"({dup['sequence'].nunique()} distinct sequences); "
          f"{(dup.groupby('sequence')['label'].nunique() > 1).sum()} of those groups have conflicting labels")
    print("Wrote clean tables, FASTA, removal_log.csv, removal_summary.csv, data_facts_check.csv")


if __name__ == "__main__":
    main()
