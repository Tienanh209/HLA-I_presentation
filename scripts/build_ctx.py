"""Dựng chỉ mục NGỮ CẢNH PROTEIN cho mô hình có ESM-C (giai đoạn 2). Chạy được ở local (CPU), không cần GPU.

  python scripts/build_ctx.py --dataset_dir data/processed/hla_af_v3 --fasta datasets/raw/human_swissprot.fasta

Với mỗi hàng của dataset.parquet (dương, N1, N2), tìm cửa sổ flank N + peptide + flank C trong chuỗi protein nguồn (cột `protein`,
mã UniProt), rồi ghi chỉ số toàn cục của residue đầu peptide trong một mảng residue nối mọi protein cần nhúng. Hàng không có vị trí
tự nhiên (N3 xáo trộn, hoặc không khớp) nhận -1 và sẽ bị bỏ khỏi dữ liệu khi cfg.ctx_dir được đặt.
Đầu ra trong <dataset_dir>/ctx/:
  ctx_start.npy        int32 (n_hàng,), CÙNG THỨ TỰ với dataset.parquet
  ctx_proteins.json    {mã: [offset, độ dài]}  (offset trong mảng residue toàn cục)
  ctx_proteins.fasta   các protein cần nhúng, theo thứ tự offset (đầu vào của scripts/embed_proteins.py)
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.utils import project_path  # noqa: E402


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            h = line[1:].split()[0]
            name = h.split("|")[1] if h.count("|") >= 2 else h          # sp|Q9XXXX|NAME_HUMAN -> Q9XXXX
            seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset_dir", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out_subdir", default="ctx")
    a = ap.parse_args()
    d = project_path(a.dataset_dir) if not Path(a.dataset_dir).is_absolute() else Path(a.dataset_dir)
    out = d / a.out_subdir
    out.mkdir(exist_ok=True)
    seqs = read_fasta(a.fasta if Path(a.fasta).is_absolute() else project_path(a.fasta))
    df = pd.read_parquet(d / "dataset.parquet", columns=["peptide", "protein", "n_flank", "c_flank", "neg_type"])
    n = len(df)
    print(f"{n:,} hàng, {len(seqs):,} protein trong fasta")

    pos = np.full(n, -1, dtype=np.int64)                           # vị trí đầu peptide TRONG protein (chưa cộng offset)
    cand = df.neg_type.ne("N3") & df.protein.notna()
    sub = df[cand]
    for prot, g in sub.groupby("protein", sort=False):
        s = seqs.get(prot)
        if s is None:
            continue
        nf, cf = g.n_flank.fillna("").values, g.c_flank.fillna("").values
        for i, p, x, y in zip(g.index.values, g.peptide.values, nf, cf):
            k = s.find(x + p + y)
            if k >= 0:
                pos[i] = k + len(x)

    ok = pos >= 0
    need = sorted(set(df.protein[ok]))
    offsets, tot = {}, 0
    for p in need:
        offsets[p] = [tot, len(seqs[p])]
        tot += len(seqs[p])
    start = np.full(n, -1, dtype=np.int64)
    off = df.protein[ok].map(lambda p: offsets[p][0]).values
    start[ok] = pos[ok] + off
    assert tot < 2**31
    np.save(out / "ctx_start.npy", start.astype(np.int32))
    json.dump(offsets, open(out / "ctx_proteins.json", "w"))
    with open(out / "ctx_proteins.fasta", "w") as f:
        for p in need:
            f.write(f">{p}\n{seqs[p]}\n")
    by = df.assign(mapped=ok).groupby("neg_type").mapped.agg(["size", "sum"])
    by["frac"] = (by["sum"] / by["size"]).round(4)
    print(by.to_string())
    print(f"{len(need):,} protein, {tot:,} residue -> {out}")


if __name__ == "__main__":
    main()
