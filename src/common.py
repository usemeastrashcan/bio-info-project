"""Shared helpers used by every pipeline step.

Keeping these in one place means every script reads the same config,
writes FASTA the same way, runs MMseqs2 the same way, and computes
metrics the same way.
"""
from __future__ import annotations

import hashlib
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

# The project root is the parent of the src/ folder.
ROOT = Path(__file__).resolve().parent.parent


# ---------------------------------------------------------------------
# Configuration and paths
# ---------------------------------------------------------------------
def load_config() -> dict:
    """Read config.yaml from the project root."""
    with open(ROOT / "config.yaml") as fh:
        return yaml.safe_load(fh)


def path(cfg: dict, key: str) -> Path:
    """Return an absolute path for a key in cfg['paths'] and make sure the folder exists."""
    p = ROOT / cfg["paths"][key]
    p.mkdir(parents=True, exist_ok=True)
    return p


def n_threads(cfg: dict) -> int:
    """Number of CPU threads to use ('auto' = all logical CPUs)."""
    t = cfg.get("threads", "auto")
    if t == "auto":
        return os.cpu_count() or 1
    return int(t)


def detect_resources() -> dict:
    """Report CPU cores, total/available RAM (GB) and free disk (GB) of the project folder."""
    mem_total = mem_avail = float("nan")
    meminfo = Path("/proc/meminfo")
    if meminfo.exists():
        # /proc/meminfo lines look like "MemTotal:  16098084 kB"
        vals = {l.split(":")[0]: int(l.split()[1]) for l in meminfo.read_text().splitlines()}
        mem_total, mem_avail = vals["MemTotal"] / 1e6, vals["MemAvailable"] / 1e6
    disk_free = shutil.disk_usage(ROOT).free / 1e9
    return {"cpu_logical": os.cpu_count(), "ram_total_gb": round(mem_total, 1),
            "ram_available_gb": round(mem_avail, 1), "disk_free_gb": round(disk_free, 1)}


def set_seeds(seed: int) -> None:
    """Seed every random number generator we use (python, numpy, torch if installed)."""
    random.seed(seed)
    np.random.seed(seed)
    try:
        import torch
        torch.manual_seed(seed)
    except ImportError:
        pass


def sha256(file: Path) -> str:
    """SHA256 checksum of a file (read in 1 MB blocks to save memory)."""
    h = hashlib.sha256()
    with open(file, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


# ---------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------
def load_clean(cfg: dict, dataset: str) -> pd.DataFrame:
    """Load data/processed/{dataset}_clean.csv (dataset = 'deeploc' or 'hpa')."""
    return pd.read_csv(path(cfg, "processed_dir") / f"{dataset}_clean.csv")


def split_names(cfg: dict) -> list[str]:
    """The 10 evaluation splits: 5 random seeds + 5 held-out partitions."""
    return ([f"random_seed{s}" for s in cfg["seeds"]]
            + [f"partition_{k}" for k in range(cfg["n_partitions"])])


def split_type(split: str) -> str:
    """'random' or 'simaware' from a split name."""
    return "random" if split.startswith("random") else "simaware"


def load_split(cfg: dict, split: str) -> tuple[list[str], list[str]]:
    """Return (train_ids, test_ids) of a saved split."""
    d = path(cfg, "splits_dir")
    train = (d / f"{split}_train.txt").read_text().split()
    test = (d / f"{split}_test.txt").read_text().split()
    return train, test


# ---------------------------------------------------------------------
# FASTA
# ---------------------------------------------------------------------
def write_fasta(ids, seqs, file: Path) -> None:
    """Write sequences to FASTA, header = id only, one sequence line per record."""
    file.parent.mkdir(parents=True, exist_ok=True)
    with open(file, "w") as fh:
        for i, s in zip(ids, seqs):
            fh.write(f">{i}\n{s}\n")


def read_fasta(file: Path) -> list[tuple[str, str]]:
    """Read a FASTA file into a list of (header, sequence)."""
    records, header, chunks = [], None, []
    for line in Path(file).read_text().splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header, chunks = line[1:].strip(), []
        elif line.strip():
            chunks.append(line.strip())
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


# ---------------------------------------------------------------------
# MMseqs2
# ---------------------------------------------------------------------
def mmseqs_bin() -> str:
    """Locate the mmseqs executable (the active env first, then PATH)."""
    candidate = Path(sys.executable).parent / "mmseqs"
    if candidate.exists():
        return str(candidate)
    found = shutil.which("mmseqs")
    if not found:
        raise FileNotFoundError("mmseqs not found. Activate the 'homology-leakage' conda env.")
    return found


def mmseqs_search_cmd(cfg: dict, query: Path, target: Path, out: Path, tmp: Path) -> list[str]:
    """Build the exact easy-search command documented in the README."""
    m = cfg["mmseqs"]
    return [mmseqs_bin(), "easy-search", str(query), str(target), str(out), str(tmp),
            "--format-output", m["format_output"],
            "-s", str(m["sensitivity"]), "-e", str(m["evalue"]),
            "--max-seqs", str(m["max_seqs"]), "--threads", str(n_threads(cfg))]


def run_mmseqs_search(cfg: dict, query_df: pd.DataFrame, target_df: pd.DataFrame,
                      name: str, log_file: Path | None = None) -> pd.DataFrame:
    """Search query proteins against target proteins and return the raw hit table.

    query_df / target_df need columns id, sequence. A fresh, empty tmp folder
    is used for every run so old MMseqs2 state can never leak into a new run.
    """
    # Train and test must be disjoint: a protein must never be compared with itself.
    overlap = set(query_df["id"]) & set(target_df["id"])
    assert not overlap, f"{name}: {len(overlap)} ids are in both query and target"

    work = path(cfg, "mmseqs_work") / name
    work.mkdir(parents=True, exist_ok=True)
    q, t, out = work / "query.fasta", work / "target.fasta", work / "hits.tsv"
    write_fasta(query_df["id"], query_df["sequence"], q)
    write_fasta(target_df["id"], target_df["sequence"], t)

    tmp = path(cfg, "mmseqs_tmp")
    shutil.rmtree(tmp)  # clear the scratch folder before every run
    tmp.mkdir(parents=True)
    cmd = mmseqs_search_cmd(cfg, q, t, out, tmp)
    with open(log_file or os.devnull, "a") as log:
        log.write("$ " + " ".join(cmd) + "\n")
        subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)

    cols = cfg["mmseqs"]["format_output"].split(",")
    hits = pd.read_csv(out, sep="\t", names=cols, dtype={"query": str, "target": str})
    shutil.rmtree(work)  # FASTA copies are only needed during the search
    return hits


def best_hits(hits: pd.DataFrame, query_ids) -> pd.DataFrame:
    """Best training hit per test protein: highest bit score, ties broken by higher identity.

    Test proteins without any hit get fident = NaN and no_hit = True.
    """
    best = (hits.sort_values(["query", "bits", "fident"], ascending=[True, False, False])
                .drop_duplicates("query"))
    best = best.rename(columns={"query": "test_id", "target": "best_target"})
    table = pd.DataFrame({"test_id": list(query_ids)}).merge(best, on="test_id", how="left")
    table["no_hit"] = table["best_target"].isna()
    table["fident_pct"] = table["fident"] * 100
    keep = ["test_id", "best_target", "fident", "fident_pct", "bits", "evalue", "qcov", "tcov", "no_hit"]
    return table[keep]


def identity_summary(ident: pd.DataFrame, cfg: dict) -> dict:
    """Mean/median/percentiles/max of best identity plus fraction above each threshold.

    Proteins without a hit count as 'not above' any threshold.
    """
    f = ident["fident"]
    out = {"n_test": len(ident), "n_no_hit": int(ident["no_hit"].sum()),
           "mean": f.mean(), "median": f.median(), "p10": f.quantile(0.1),
           "p25": f.quantile(0.25), "p75": f.quantile(0.75), "p90": f.quantile(0.9),
           "max": f.max()}
    for thr in cfg["identity_bins"]["thresholds_report"]:
        # NaN > thr is False, so "no hit" proteins are counted as below the threshold
        out[f"frac_gt_{int(thr * 100)}"] = float((f > thr).mean())
    return out


# ---------------------------------------------------------------------
# Metrics (from a confusion matrix, fast enough for bootstrapping)
# ---------------------------------------------------------------------
def confusion(y_true: np.ndarray, y_pred: np.ndarray, k: int) -> np.ndarray:
    """k x k confusion matrix (rows = true class index, cols = predicted index)."""
    return np.bincount(y_true * k + y_pred, minlength=k * k).reshape(k, k)


def metrics_from_cm(cm: np.ndarray, eval_classes=None) -> dict:
    """Accuracy, macro-F1 and multiclass MCC from a confusion matrix.

    eval_classes: indices of classes averaged in macro-F1 (default: all). For
    HPA we average only over the 4 classes present, but predictions of the
    missing class still count as errors because they reduce recall of the true class.
    """
    cm = cm.astype(float)
    n = cm.sum()
    tp = np.diag(cm)
    pred_tot, true_tot = cm.sum(0), cm.sum(1)
    # Per-class precision/recall; 0 when the denominator is 0 (sklearn's zero_division=0)
    prec = np.divide(tp, pred_tot, out=np.zeros_like(tp), where=pred_tot > 0)
    rec = np.divide(tp, true_tot, out=np.zeros_like(tp), where=true_tot > 0)
    f1 = np.divide(2 * prec * rec, prec + rec, out=np.zeros_like(tp), where=(prec + rec) > 0)
    idx = np.arange(len(tp)) if eval_classes is None else np.asarray(eval_classes)
    # Multiclass MCC (Gorodkin's R_K, same formula sklearn uses)
    cov_ytyp = tp.sum() * n - (pred_tot * true_tot).sum()
    cov_ypyp = n ** 2 - (pred_tot ** 2).sum()
    cov_ytyt = n ** 2 - (true_tot ** 2).sum()
    denom = np.sqrt(cov_ypyp * cov_ytyt)
    mcc = cov_ytyp / denom if denom > 0 else 0.0
    return {"accuracy": tp.sum() / n if n else np.nan, "macro_f1": f1[idx].mean(), "mcc": mcc,
            "per_class_f1": f1, "per_class_precision": prec, "per_class_recall": rec}
