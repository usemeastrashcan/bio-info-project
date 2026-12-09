#!/usr/bin/env python
"""Make a similarity-aware ("leakage-free") train/test split for any labelled protein FASTA.

How it works (plain English):
  1. MMseqs2 groups the proteins into clusters of similar sequences
     (members share >= --max-identity sequence identity over >= --coverage of their length).
  2. Whole clusters are put on one side of the split. A protein's close relatives
     therefore end up on the same side, so the test set cannot be "solved" by
     remembering a near-copy from the training set.
  3. Clusters are assigned greedily (largest first) to whichever side brings the test
     set's per-class counts closer to the requested fraction of each class.
  4. An MMseqs2 search of test vs train then reports, honestly, the highest identity
     that still remains between the two sets (clustering is a heuristic, so some
     test proteins can still have a weaker or partial-length hit above the threshold).

Input labels: either in the FASTA header as ">id|label" or in a CSV with columns id,label.

Example (demo used in this project):
  python src/make_leakage_free_split.py --fasta data/processed/deeploc.fasta \\
      --labels data/processed/deeploc_clean.csv --max-identity 0.3 --test-fraction 0.2 \\
      --seed 0 --outdir results/tool_demo

Outputs in --outdir: train.fasta, test.fasta (headers ">id|label"), clusters.tsv,
assignment.csv, identity_test_vs_train.csv, report.json and report.md.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import best_hits, mmseqs_bin, read_fasta, write_fasta  # noqa: E402


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--fasta", required=True, help="protein FASTA; header '>id|label' unless --labels is given")
    p.add_argument("--labels", help="optional CSV with columns id,label")
    p.add_argument("--max-identity", type=float, default=0.3, help="cluster identity threshold (0-1), default 0.3")
    p.add_argument("--coverage", type=float, default=0.8, help="alignment coverage for clustering (-c), default 0.8")
    p.add_argument("--test-fraction", type=float, default=0.2, help="fraction of proteins in the test set, default 0.2")
    p.add_argument("--seed", type=int, default=0, help="random seed (breaks ties between equal-size clusters)")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--sensitivity", type=float, default=7.5, help="MMseqs2 -s for the verification search")
    p.add_argument("--outdir", required=True)
    return p.parse_args(argv)


def load_input(fasta: str, labels_csv: str | None) -> pd.DataFrame:
    """Return a table id, sequence, label."""
    recs = read_fasta(Path(fasta))
    if labels_csv:
        df = pd.DataFrame(recs, columns=["id", "sequence"])
        df["id"] = df["id"].str.split().str[0]
        lab = pd.read_csv(labels_csv, usecols=["id", "label"], dtype=str)
        df = df.merge(lab, on="id", how="left")
    else:
        # header format ">id|label"
        df = pd.DataFrame([(h.split("|")[0], s, h.split("|")[1] if "|" in h else None) for h, s in recs],
                          columns=["id", "sequence", "label"])
    missing = df["label"].isna().sum()
    if missing:
        raise SystemExit(f"{missing} sequences have no label")
    if df["id"].duplicated().any():
        raise SystemExit("duplicate ids in the FASTA file")
    return df


def run(cmd: list[str], log: Path) -> None:
    """Run an MMseqs2 command, appending its output to a log file."""
    with open(log, "a") as fh:
        fh.write("$ " + " ".join(cmd) + "\n")
        subprocess.run(cmd, check=True, stdout=fh, stderr=subprocess.STDOUT)


def cluster(df: pd.DataFrame, args, out: Path) -> pd.DataFrame:
    """Cluster with mmseqs easy-cluster; returns a table id -> cluster representative."""
    tmp = out / "tmp"
    shutil.rmtree(tmp, ignore_errors=True)
    write_fasta(df["id"], df["sequence"], out / "all.fasta")
    run([mmseqs_bin(), "easy-cluster", str(out / "all.fasta"), str(out / "clu"), str(tmp),
         "--min-seq-id", str(args.max_identity), "-c", str(args.coverage), "--cov-mode", "0",
         "--threads", str(args.threads)], out / "mmseqs.log")
    clusters = pd.read_csv(out / "clu_cluster.tsv", sep="\t", names=["rep", "id"], dtype=str)
    # keep only the cluster table; remove MMseqs2's extra FASTA outputs and scratch space
    for f in ["clu_all_seqs.fasta", "clu_rep_seq.fasta", "all.fasta"]:
        (out / f).unlink(missing_ok=True)
    (out / "clu_cluster.tsv").rename(out / "clusters.tsv")
    shutil.rmtree(tmp, ignore_errors=True)
    return clusters


def assign_clusters(df: pd.DataFrame, frac: float, seed: int) -> pd.Series:
    """Greedy: largest clusters first; put a cluster in test if that moves the test set's
    class counts closer to frac x (class total). Returns 'train'/'test' per protein id."""
    classes = sorted(df["label"].unique())
    target = df["label"].value_counts().reindex(classes).to_numpy() * frac
    counts = pd.crosstab(df["rep"], df["label"]).reindex(columns=classes, fill_value=0)
    rng = np.random.default_rng(seed)
    # random tie-break between equally large clusters, then sort by size (largest first)
    order = counts.assign(size=counts.sum(1), r=rng.random(len(counts))).sort_values(["size", "r"], ascending=False)
    test_counts = np.zeros(len(classes))
    side = {}
    for rep, row in order.iterrows():
        c = row[classes].to_numpy(dtype=float)
        # distance of the test class counts from the target, without vs with this cluster
        if np.abs(test_counts + c - target).sum() < np.abs(test_counts - target).sum():
            test_counts += c
            side[rep] = "test"
        else:
            side[rep] = "train"
    return df["rep"].map(side)


def verify(train: pd.DataFrame, test: pd.DataFrame, args, out: Path) -> pd.DataFrame:
    """Search test vs train (sensitive settings) and return each test protein's best hit."""
    tmp = out / "tmp"
    shutil.rmtree(tmp, ignore_errors=True)
    write_fasta(train["id"], train["sequence"], out / "_train_plain.fasta")
    write_fasta(test["id"], test["sequence"], out / "_test_plain.fasta")
    hits_file = out / "_hits.tsv"
    fmt = "query,target,fident,alnlen,evalue,bits,qcov,tcov"
    run([mmseqs_bin(), "easy-search", str(out / "_test_plain.fasta"), str(out / "_train_plain.fasta"),
         str(hits_file), str(tmp), "--format-output", fmt, "-s", str(args.sensitivity), "-e", "10",
         "--max-seqs", "1000", "--threads", str(args.threads)], out / "mmseqs.log")
    hits = pd.read_csv(hits_file, sep="\t", names=fmt.split(","), dtype={"query": str, "target": str})
    for f in ["_train_plain.fasta", "_test_plain.fasta", "_hits.tsv"]:
        (out / f).unlink()
    shutil.rmtree(tmp, ignore_errors=True)
    best = best_hits(hits, test["id"])
    # also: the highest identity among hits that cover >= coverage of the query (what clustering controls)
    covered = hits[hits["qcov"] >= args.coverage].groupby("query")["fident"].max()
    best["max_fident_with_coverage"] = best["test_id"].map(covered)
    return best


def main(argv=None) -> None:
    args = parse_args(argv)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "mmseqs.log").write_text("")
    df = load_input(args.fasta, args.labels)
    clusters = cluster(df, args, out)
    df = df.merge(clusters, on="id", how="left")
    assert df["rep"].notna().all(), "some proteins are missing from the cluster table"
    df["side"] = assign_clusters(df, args.test_fraction, args.seed)
    df[["id", "label", "rep", "side"]].rename(columns={"rep": "cluster"}).to_csv(out / "assignment.csv", index=False)

    train, test = df[df.side == "train"], df[df.side == "test"]
    # no cluster may be split across the two sides
    assert not set(train["rep"]) & set(test["rep"])
    for name, part in [("train", train), ("test", test)]:
        write_fasta(part["id"] + "|" + part["label"], part["sequence"], out / f"{name}.fasta")

    ident = verify(train, test, args, out)
    ident.to_csv(out / "identity_test_vs_train.csv", index=False)
    f = ident["fident"]
    report = {
        "input": args.fasta, "max_identity": args.max_identity, "coverage": args.coverage,
        "test_fraction_requested": args.test_fraction, "seed": args.seed,
        "n_proteins": len(df), "n_clusters": int(df["rep"].nunique()),
        "n_train": len(train), "n_test": len(test), "test_fraction_achieved": round(len(test) / len(df), 4),
        "class_counts_train": train["label"].value_counts().to_dict(),
        "class_counts_test": test["label"].value_counts().to_dict(),
        "test_class_fraction": (test["label"].value_counts() / df["label"].value_counts()).round(4).to_dict(),
        "verification": {
            "max_best_hit_identity": float(f.max()), "mean_best_hit_identity": float(f.mean()),
            "median_best_hit_identity": float(f.median()), "n_test_without_hit": int(ident["no_hit"].sum()),
            "frac_test_best_identity_gt_30": float((f > 0.3).mean()),
            "frac_test_best_identity_gt_50": float((f > 0.5).mean()),
            "frac_test_best_identity_gt_90": float((f > 0.9).mean()),
            "max_identity_with_query_coverage_ge_c": float(ident["max_fident_with_coverage"].max()),
        },
    }
    (out / "report.json").write_text(json.dumps(report, indent=1))
    v = report["verification"]
    md = [f"# Leakage-free split report", "",
          f"- Input: `{args.fasta}` ({len(df)} proteins, {report['n_clusters']} clusters at "
          f">= {args.max_identity:.0%} identity / {args.coverage:.0%} coverage)",
          f"- Train: {len(train)}  Test: {len(test)} (requested fraction {args.test_fraction}, achieved {report['test_fraction_achieved']})",
          "", "| class | train | test | test fraction |", "|---|---|---|---|"]
    for c in sorted(df["label"].unique()):
        md.append(f"| {c} | {report['class_counts_train'].get(c, 0)} | {report['class_counts_test'].get(c, 0)} | "
                  f"{report['test_class_fraction'].get(c, 0):.3f} |")
    md += ["", "## Verification (MMseqs2 easy-search test vs train, -s %.1f)" % args.sensitivity, "",
           f"- Highest best-hit identity of any test protein: **{v['max_best_hit_identity']:.3f}**",
           f"- Mean / median best-hit identity: {v['mean_best_hit_identity']:.3f} / {v['median_best_hit_identity']:.3f}",
           f"- Test proteins with no hit at all: {v['n_test_without_hit']}",
           f"- Fraction of test proteins with best identity > 30% / 50% / 90%: "
           f"{v['frac_test_best_identity_gt_30']:.3f} / {v['frac_test_best_identity_gt_50']:.3f} / {v['frac_test_best_identity_gt_90']:.3f}",
           f"- Highest identity among hits covering >= {args.coverage:.0%} of the test protein: "
           f"{v['max_identity_with_query_coverage_ge_c']:.3f}",
           "", "Note: clustering is a heuristic. Hits above the threshold can remain, usually over short",
           "regions (low coverage). The numbers above are reported as found, not hidden."]
    (out / "report.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
