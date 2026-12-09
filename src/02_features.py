"""Step 2: compute per-protein features (they do not depend on any split).

(A) Composition features, 420 numbers per protein:
    - amino acid composition (AAC): fraction of each of the 20 amino acids (sums to 1)
    - dipeptide composition (DPC): fraction of each of the 400 ordered pairs of
      neighbouring residues (sums to 1)
    -> data/processed/features_aac_dpc_{deeploc,hpa}.parquet  (id + 420 columns)

(B) ESM-2 embeddings (esm2_t6_8M_UR50D), mean of the last layer over real
    residues only (BOS/EOS/padding excluded), 320 numbers per protein.
    Sequences longer than esm.max_residues are truncated (start of the sequence is kept).
    -> data/processed/esm2_8M_{deeploc,hpa}.npy + esm2_8M_{deeploc,hpa}_ids.txt
    Work is saved in chunks of ~1000 proteins, so a crash can resume.

Usage:  python src/02_features.py [--part aac|esm|all]
"""
import argparse
import time

import numpy as np
import pandas as pd

from common import load_clean, load_config, n_threads, path, set_seeds

AA = "ACDEFGHIKLMNPQRSTVWY"
# Lookup table: ASCII code -> amino acid index 0..19 (sequences only contain these 20 after filtering)
AA_INDEX = np.full(128, -1, dtype=np.int64)
AA_INDEX[np.frombuffer(AA.encode(), dtype=np.uint8)] = np.arange(20)
AAC_COLS = [f"AAC_{a}" for a in AA]
DPC_COLS = [f"DPC_{a}{b}" for a in AA for b in AA]


def composition(seq: str) -> np.ndarray:
    """Return the 420 composition features (20 AAC + 400 DPC fractions) of one sequence."""
    idx = AA_INDEX[np.frombuffer(seq.encode(), dtype=np.uint8)]
    assert (idx >= 0).all(), "sequence contains a non-standard residue"
    aac = np.bincount(idx, minlength=20) / len(idx)
    # Each neighbouring pair (a, b) gets the code a*20+b, a number from 0 to 399.
    pairs = idx[:-1] * 20 + idx[1:]
    dpc = np.bincount(pairs, minlength=400) / len(pairs)
    return np.concatenate([aac, dpc])


def compute_aac_dpc(cfg: dict) -> None:
    """Compute and save composition features for both datasets."""
    out_dir = path(cfg, "processed_dir")
    for ds in ["deeploc", "hpa"]:
        out = out_dir / f"features_aac_dpc_{ds}.parquet"
        if out.exists():
            print(f"  {out.name} exists, skipping")
            continue
        df = load_clean(cfg, ds)
        X = np.vstack([composition(s) for s in df["sequence"]])
        feats = pd.DataFrame(X, columns=AAC_COLS + DPC_COLS)
        feats.insert(0, "id", df["id"].values)
        feats.to_parquet(out, index=False)
        print(f"  {ds}: AAC+DPC matrix {X.shape}, "
              f"AAC sums in [{X[:, :20].sum(1).min():.6f}, {X[:, :20].sum(1).max():.6f}], "
              f"DPC sums in [{X[:, 20:].sum(1).min():.6f}, {X[:, 20:].sum(1).max():.6f}]")


# ---------------------------------------------------------------------
# ESM-2
# ---------------------------------------------------------------------
def make_batches(lengths: np.ndarray, max_tokens: int) -> list[list[int]]:
    """Group positions (already sorted by length) into batches whose padded size stays under max_tokens."""
    batches, current, longest = [], [], 0
    for i, L in enumerate(lengths):
        L = int(L) + 2  # +2 for the BOS and EOS tokens
        # padded batch size = number of sequences x longest sequence in the batch
        if current and max(longest, L) * (len(current) + 1) > max_tokens:
            batches.append(current)
            current, longest = [], 0
        current.append(i)
        longest = max(longest, L)
    if current:
        batches.append(current)
    return batches


def embed_chunk(seqs: list[str], tokenizer, model, max_tokens: int) -> np.ndarray:
    """Mean-pooled last-layer embeddings for a list of (length-sorted, truncated) sequences."""
    import torch

    out = np.zeros((len(seqs), model.config.hidden_size), dtype=np.float32)
    for batch in make_batches(np.array([len(s) for s in seqs]), max_tokens):
        enc = tokenizer([seqs[i] for i in batch], return_tensors="pt", padding=True)
        with torch.no_grad():
            hidden = model(**enc).last_hidden_state            # (batch, tokens, 320)
        mask = enc["attention_mask"].clone()
        mask[:, 0] = 0                                         # drop the BOS token
        lengths = enc["attention_mask"].sum(1)                 # real tokens incl. BOS/EOS
        mask[torch.arange(len(batch)), lengths - 1] = 0        # drop the EOS token
        # sanity: number of kept tokens must equal the number of residues
        assert (mask.sum(1) == torch.tensor([len(seqs[i]) for i in batch])).all()
        pooled = (hidden * mask.unsqueeze(-1)).sum(1) / mask.sum(1, keepdim=True)
        out[batch] = pooled.numpy()
    return out


def compute_esm(cfg: dict) -> None:
    """Embed both datasets with ESM-2, saving chunks so the job can resume after a crash."""
    import torch
    from transformers import AutoTokenizer, EsmModel

    set_seeds(0)
    torch.set_num_threads(n_threads(cfg))
    e = cfg["esm"]
    out_dir, chunk_dir = path(cfg, "processed_dir"), path(cfg, "esm_chunk_dir")
    tokenizer = AutoTokenizer.from_pretrained(e["model_name"])
    # add_pooling_layer=False: we only need the last hidden layer, not the (untrained) pooler
    model = EsmModel.from_pretrained(e["model_name"], add_pooling_layer=False).eval()
    max_res = e["max_residues"]
    print(f"  ESM-2 {e['model_name']} on CPU with {n_threads(cfg)} threads, truncation at {max_res} residues")

    for ds in ["hpa", "deeploc"]:  # the small HPA set first, as a quick timing check
        final, id_file = out_dir / f"esm2_8M_{ds}.npy", out_dir / f"esm2_8M_{ds}_ids.txt"
        if final.exists() and id_file.exists():
            print(f"  {final.name} exists, skipping")
            continue
        df = load_clean(cfg, ds)
        seqs = df["sequence"].str[:max_res].tolist()  # truncation keeps the N-terminal part
        print(f"  {ds}: {len(seqs)} proteins, {int((df['sequence'].str.len() > max_res).sum())} truncated")
        order = np.argsort([len(s) for s in seqs], kind="stable")  # short to long: less padding
        step = e["checkpoint_every"]
        start_time, done_new, done_res = time.time(), 0, 0
        total_res = sum(len(s) for s in seqs)
        for c, begin in enumerate(range(0, len(order), step)):
            chunk_file = chunk_dir / f"{ds}_trunc{max_res}_chunk{c:03d}.npy"
            if chunk_file.exists():
                continue  # already done in an earlier (interrupted) run
            pos = order[begin:begin + step]
            emb = embed_chunk([seqs[i] for i in pos], tokenizer, model, e["max_tokens_per_batch"])
            np.save(chunk_file, emb)
            done_new += len(pos)
            done_res += sum(len(seqs[i]) for i in pos)
            elapsed = time.time() - start_time
            # Rough projection: runtime grows with the number of residues processed
            projected = elapsed / done_res * total_res / 60
            print(f"    chunk {c:03d}: {begin + len(pos)}/{len(order)} proteins, "
                  f"{elapsed / 60:.1f} min elapsed, ~{projected:.0f} min projected for this dataset", flush=True)
            if projected > e["slow_limit_minutes"]:
                print(f"    WARNING: projected runtime exceeds {e['slow_limit_minutes']} min; consider "
                      f"setting esm.max_residues to {e['fallback_max_residues']} in config.yaml", flush=True)
        # Put the chunks back together in the original (clean table) order.
        emb = np.zeros((len(seqs), model.config.hidden_size), dtype=np.float32)
        for c, begin in enumerate(range(0, len(order), step)):
            emb[order[begin:begin + step]] = np.load(chunk_dir / f"{ds}_trunc{max_res}_chunk{c:03d}.npy")
        assert np.isfinite(emb).all() and (np.abs(emb).sum(1) > 0).all()
        np.save(final, emb)
        id_file.write_text("\n".join(df["id"]) + "\n")
        print(f"  {ds}: saved embeddings {emb.shape} -> {final.name}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", choices=["aac", "esm", "all"], default="all")
    args = parser.parse_args()
    cfg = load_config()
    if args.part in ("aac", "all"):
        print("Composition features (AAC + DPC):")
        compute_aac_dpc(cfg)
    if args.part in ("esm", "all"):
        print("ESM-2 embeddings:")
        compute_esm(cfg)


if __name__ == "__main__":
    main()
