"""Nhúng PEPTIDE TRẦN (cắt protein TRƯỚC khi đưa vào PLM) bằng ESM C đóng băng + PCA 128 chiều.

Đối chứng trực tiếp cho `scripts/embed_proteins.py` (nhúng nguyên chuỗi protein rồi mới cắt):
  - Ghi đúng định dạng `ctx_start.npy`, `ctx_emb.npy` (float16), `pca.npz` vào `<dataset_dir>/<out_subdir>/` (mặc định `bare`).
  - Nhờ dùng cùng định dạng với `ctx/`, `VarGraphNet` chạy cùng kiến trúc, cùng chiều 128, cùng cổng hợp nhất:
    khác biệt DUY NHẤT là ESM C thấy peptide trần 8-11 aa thay vì toàn bộ chuỗi protein nguồn.

Cách chạy:
  python scripts/embed_bare.py --dataset_dir /content/data/hla_af_v3                 # GPU (L4/T4)
  python scripts/embed_bare.py --dataset_dir data_sample/processed/sample_af --fake  # CPU, embedding giả để smoke test
"""
import argparse
import os
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.utils import project_path  # noqa: E402

AAS = "ACDEFGHIKLMNPQRSTVWY"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset_dir", required=True)
    ap.add_argument("--out_subdir", default="bare")
    ap.add_argument("--model", default="esmc600m")
    ap.add_argument("--dim", type=int, default=128)
    ap.add_argument("--hf_cache", default="/content/hf")
    ap.add_argument("--batch_size", type=int, default=2048)
    ap.add_argument("--pca_peptides", type=int, default=20_000)
    ap.add_argument("--fake", action="store_true")
    a = ap.parse_args()

    d = project_path(a.dataset_dir) if not Path(a.dataset_dir).is_absolute() else Path(a.dataset_dir)
    out = d / a.out_subdir
    out.mkdir(exist_ok=True)

    cols = ["peptide", "neg_type", "split"]
    import pyarrow.parquet as pq
    hdr = set(pq.ParquetFile(d / "dataset.parquet").schema.names)
    if "ext_known" in hdr:
        cols.append("ext_known")
    df = pd.read_parquet(d / "dataset.parquet", columns=cols)
    keep = df.neg_type.ne("N3") & df.peptide.str.len().isin([8, 9, 10, 11])
    if "ext_known" in df.columns:
        keep &= ~((df.split == "ext_test") & df.ext_known.astype(bool))

    # Gán offset cho mỗi peptide duy nhất (sắp theo độ dài để batch đệm tối ưu)
    peps = sorted(set(df.loc[keep, "peptide"].values), key=lambda s: (len(s), s))
    offs = {}
    tot = 0
    for p in peps:
        offs[p] = tot
        tot += len(p)
    assert tot < 2**31

    start = np.full(len(df), -1, dtype=np.int32)
    idx_keep = np.flatnonzero(keep.values)
    start[idx_keep] = np.fromiter((offs[p] for p in df.peptide.values[idx_keep]), dtype=np.int32, count=len(idx_keep))
    np.save(out / "ctx_start.npy", start)
    print(f"bare: {len(idx_keep):,}/{len(df):,} hàng -> {len(peps):,} peptide duy nhất, {tot:,} residue", flush=True)

    out_tmp = out / "ctx_emb.tmp.npy"
    arr = np.lib.format.open_memmap(out_tmp, mode="w+", dtype=np.float16, shape=(tot, a.dim))

    if a.fake:
        r = np.random.default_rng(0)
        A = r.normal(size=(21, a.dim)).astype(np.float16)
        for p in peps:
            o = offs[p]
            idx = np.array([AAS.find(c) if c in AAS else 20 for c in p])
            arr[o:o + len(p)] = A[idx]
        arr.flush()
        os.replace(out_tmp, out / "ctx_emb.npy")
        print(f"xong (embedding giả) -> {out / 'ctx_emb.npy'}")
        return

    from src.hla.plm import PLMStore
    dev = torch.device("cuda")
    store = PLMStore(SimpleNamespace(hf_cache=a.hf_cache, emb_dir="/content/emb_cache"), dev, [])
    tok, mod, _ = store._load(a.model)
    for p_ in mod.parameters():
        p_.requires_grad_(False)
    use_bf16 = torch.cuda.is_bf16_supported()
    amp_dtype = torch.bfloat16 if use_bf16 else torch.float16

    def run(batch):
        tk = tok(batch, return_tensors="pt", padding=True).to(dev)
        with torch.no_grad(), torch.autocast("cuda", dtype=amp_dtype):
            h = mod(**tk).last_hidden_state.float()
        if not torch.isfinite(h).all():
            with torch.no_grad():
                h = mod(**tk).last_hidden_state.float()
        return h

    # ---- PCA trên mẫu peptide từ dev ----
    rs = np.random.default_rng(0)
    dev_peps = sorted(set(df.loc[keep & (df.split == "dev"), "peptide"].values))
    pick = rs.choice(len(dev_peps), min(a.pca_peptides, len(dev_peps)), replace=False)
    samp = [dev_peps[i] for i in sorted(pick)]
    feats = []
    for i in range(0, len(samp), a.batch_size):
        b = samp[i:i + a.batch_size]
        h = run(b)
        for j, s in enumerate(b):
            feats.append(h[j, 1:1 + len(s)].half().cpu())
    X = torch.cat(feats).float().to(dev)
    mean = X.mean(0)
    Xc = X - mean
    ev, V = torch.linalg.eigh(Xc.T @ Xc / len(Xc))
    comps = V[:, -a.dim:].flip(1)
    ratio = float(ev[-a.dim:].sum() / ev.sum())
    print(f"PCA (bf16={use_bf16}): {len(X):,} residue mẫu, H={X.shape[1]}, {a.dim} chiều giữ {ratio:.3f} phương sai", flush=True)
    np.savez(out / "pca.npz", mean=mean.cpu().numpy(), comps=comps.cpu().numpy(), explained=ratio)
    del X, Xc, feats

    # ---- nhúng toàn bộ peptide duy nhất ----
    t0, last = time.time(), 0.0
    for i in range(0, len(peps), a.batch_size):
        b = peps[i:i + a.batch_size]
        h = run(b)
        z = ((h - mean) @ comps).half().cpu().numpy()
        for j, s in enumerate(b):
            o = offs[s]
            arr[o:o + len(s)] = z[j, 1:1 + len(s)]
        done = min(i + a.batch_size, len(peps))
        if time.time() - last > 60 or done == len(peps):
            last = time.time()
            print(f"   {done:,}/{len(peps):,} peptide ({time.time() - t0:.0f}s)", flush=True)
    arr.flush()
    assert np.isfinite(np.asarray(arr[::997])).all(), "embedding có NaN/inf"
    os.replace(out_tmp, out / "ctx_emb.npy")
    print(f"xong: {tot:,} residue x {a.dim} -> {out / 'ctx_emb.npy'} ({(time.time() - t0) / 60:.1f} phút)", flush=True)


if __name__ == "__main__":
    main()
