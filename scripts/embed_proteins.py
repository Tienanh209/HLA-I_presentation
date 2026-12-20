"""Nhúng CẢ CHUỖI protein bằng ESM C đóng băng, chiếu xuống `dim` chiều bằng PCA cố định, ghi mảng residue toàn cục (giai đoạn 2).

  python scripts/embed_proteins.py --ctx_dir /content/data/hla_af_v3/ctx            # GPU
  python scripts/embed_proteins.py --ctx_dir data_sample/processed/sample_af/ctx --fake   # CPU, embedding giả để gỡ lỗi

Đọc ctx_proteins.fasta (do scripts/build_ctx.py tạo) và ghi ctx_emb.npy float16 (tổng_residue, dim) theo đúng offset trong
ctx_proteins.json, cùng pca.npz (mean, thành phần, tỉ lệ phương sai). Protein dài hơn 1022 residue được cắt thành các khối chồng
nhau (lề 64) và ghép lại bằng phần giữa của mỗi khối. Chạy lại thì dùng tiếp ctx_emb.npy chưa hoàn tất bị bỏ: ghi vào file tạm rồi đổi tên.
"""
import argparse
import json
import os
import re
import shutil
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from scripts.build_ctx import read_fasta  # noqa: E402

W, M = 1022, 64                       # độ dài khối và lề chồng nhau
AAS = "ACDEFGHIKLMNPQRSTVWY"


def chunks(L):
    """[(s, e, keep_lo, keep_hi)] phủ [0, L) bằng phần giữa của từng khối."""
    out, s = [], 0
    while True:
        e = min(s + W, L)
        out.append((s, e, s if s == 0 else s + M, e if e == L else e - M))
        if e == L:
            return out
        s += W - 2 * M


def fake_embed(seq, dim):
    """Embedding giả có ngữ cảnh (trung bình trượt) để thử code: không dùng cho khoa học."""
    r = np.random.default_rng(0)
    A, B = r.normal(size=(21, dim)), r.normal(size=(21, dim))
    idx = np.array([AAS.find(c) if c in AAS else 20 for c in seq])
    x = A[idx]
    k = np.ones(7) / 7
    ctx = np.stack([np.convolve(B[idx][:, j], k, mode="same") for j in range(dim)], 1)
    return (x + ctx).astype(np.float16)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ctx_dir", required=True)
    ap.add_argument("--train_pool", type=Path, help="Source dataset.parquet for train-only PCA")
    ap.add_argument("--out_dir", default=None, help="thư mục ghi ctx_emb.npy + pca.npz (mặc định: ghi đè vào ctx_dir)")
    ap.add_argument("--model", default="esmc600m")
    ap.add_argument("--dim", type=int, default=128)
    ap.add_argument("--hf_cache", default="/content/hf")
    ap.add_argument("--token_budget", type=int, default=16000)
    ap.add_argument("--pca_proteins", type=int, default=400)
    ap.add_argument("--fake", action="store_true")
    a = ap.parse_args()
    d = Path(a.ctx_dir)
    out = Path(a.out_dir) if a.out_dir else d
    out.mkdir(parents=True, exist_ok=True)
    offs = json.load(open(d / "ctx_proteins.json"))
    seqs = read_fasta(d / "ctx_proteins.fasta")
    total = sum(v[1] for v in offs.values())
    print(f"[{a.model}] {len(seqs):,} protein, {total:,} residue -> {out}", flush=True)
    out_tmp = out / "ctx_emb.tmp.npy"
    arr = np.lib.format.open_memmap(out_tmp, mode="w+", dtype=np.float16, shape=(total, a.dim))

    if a.fake:
        for p, s in seqs.items():
            o = offs[p][0]
            arr[o:o + len(s)] = fake_embed(s, a.dim)
        arr.flush()
        os.replace(out_tmp, out / "ctx_emb.npy")
        if out != d and (d / "ctx_start.npy").exists():
            shutil.copy2(d / "ctx_start.npy", out / "ctx_start.npy")
        print("xong (embedding giả)")
        return

    from src.hla.plm import PLM_IDS, PLMStore
    dev = torch.device("cuda")
    store = PLMStore(SimpleNamespace(hf_cache=a.hf_cache, emb_dir="/content/emb_cache"), dev, [])
    tok, mod, spaced = store._load(a.model)
    mid = PLM_IDS.get(a.model, a.model)
    is_t5 = "prot_t5" in mid or "ankh" in mid
    is_ankh = "ankh" in mid
    is_amplify = "AMPLIFY" in mid
    off = 0 if is_t5 else 1
    amp_dtype = torch.bfloat16 if torch.cuda.is_bf16_supported() else torch.float16
    if is_t5:
        mod = mod.to(amp_dtype if amp_dtype == torch.bfloat16 else torch.float32)
    for p_ in mod.parameters():
        p_.requires_grad_(False)

    def _tokenize(cs):
        if spaced:
            cs = [re.sub(r"[UZOB]", "X", c) for c in cs]
        if is_ankh:
            v = tok.get_vocab() if not isinstance(tok, tuple) else tok[1]
            eos, unk, pad = v.get("</s>", 1), v.get("<unk>", 2), v.get("<pad>", 0)
            rows = [[v.get(ch, unk) for ch in c] + [eos] for c in cs]
            ml = max(len(r) for r in rows)
            ids = torch.tensor([r + [pad] * (ml - len(r)) for r in rows], dtype=torch.long, device=dev)
            mask = torch.tensor([[1] * len(r) + [0] * (ml - len(r)) for r in rows], dtype=torch.long, device=dev)
            return {"input_ids": ids, "attention_mask": mask}
        if is_amplify:
            cs = [re.sub(r"[UZOB]", "X", c) for c in cs]
            tk = tok(cs, add_special_tokens=True, padding=True, return_tensors="pt").to(dev)
            if "attention_mask" in tk:
                # AMPLIFY expects additive attention_mask: 0.0 for valid tokens, -inf for padding
                tk["attention_mask"] = torch.where(tk["attention_mask"].bool(), 0.0, float("-inf"))
            return tk
        if isinstance(tok, tuple):
            if tok[0] == "t5":
                sp = tok[1]
                rows = [sp.encode(" ".join(c)) + [sp.eos_id()] for c in cs]
                pad = sp.pad_id() if sp.pad_id() >= 0 else 0
            else:
                v = tok[1]
                cls, sep, unk, pad = v.get("[CLS]", 2), v.get("[SEP]", 3), v.get("[UNK]", 1), v.get("[PAD]", 0)
                rows = [[cls] + [v.get(ch, unk) for ch in c] + [sep] for c in cs]
            ml = max(len(r) for r in rows)
            ids = torch.tensor([r + [pad] * (ml - len(r)) for r in rows], dtype=torch.long, device=dev)
            mask = torch.tensor([[1] * len(r) + [0] * (ml - len(r)) for r in rows], dtype=torch.long, device=dev)
            return {"input_ids": ids, "attention_mask": mask}
        return tok([" ".join(c) for c in cs] if spaced else cs, return_tensors="pt", padding=True).to(dev)

    def run(batch):
        """batch: [(prot, seq_chunk)] -> list mảng (len, H) float32 trên GPU (bf16/fp16 autocast, quay về fp32 nếu NaN)."""
        tk = _tokenize([c for _, c in batch])
        for amp in (True, False):
            with torch.no_grad(), torch.autocast("cuda", dtype=amp_dtype, enabled=amp):
                out_m = mod(**tk, output_hidden_states=True) if is_amplify else mod(**tk)
                h = (out_m.hidden_states[-1] if is_amplify else out_m.last_hidden_state).float()
            if torch.isfinite(h).all():
                break
        return [h[i, off:off + len(c)] for i, (_, c) in enumerate(batch)]

    items = []                                                         # (prot, s, e, lo, hi)
    for p, s in seqs.items():
        for (cs, ce, lo, hi) in chunks(len(s)):
            items.append((p, cs, ce, lo, hi))
    items.sort(key=lambda t: t[2] - t[1])

    def batches(its):
        """its đã sắp tăng dần theo độ dài: độ dài đệm của cả lô = độ dài khối cuối."""
        cur = []
        for it in its:
            n = it[2] - it[1] + 2
            if cur and (len(cur) + 1) * n > a.token_budget:
                yield cur
                cur = []
            cur.append(it)
        if cur:
            yield cur

    # ---- PCA trên mẫu residue của vài protein ----
    rs = np.random.default_rng(0)
    names = list(seqs)
    if a.train_pool:
        import pandas as pd
        pool = pd.read_parquet(a.train_pool, columns=["protein", "split", "fold", "label"])
        train = set(pool.loc[(pool.split == "dev") & (pool.fold == 1) & (pool.label == 1), "protein"])
        names = [name for name in names if name in train]
        if not names:
            raise ValueError("No train proteins overlap the embedding index")
    pick = rs.choice(len(names), min(a.pca_proteins, len(names)), replace=False)
    samp = [(names[i], seqs[names[i]][:W]) for i in sorted(pick)]
    feats = []
    for i in range(0, len(samp), 16):
        feats += [h.half().cpu() for h in run(samp[i:i + 16])]
    X = torch.cat(feats).float().to(dev)
    mean = X.mean(0)
    Xc = X - mean
    ev, V = torch.linalg.eigh(Xc.T @ Xc / len(Xc))
    comps = V[:, -a.dim:].flip(1)                                       # (H, dim): trục có phương sai lớn nhất trước
    ratio = float(ev[-a.dim:].sum() / ev.sum())
    print(f"PCA: {len(X):,} residue mẫu, H={X.shape[1]}, {a.dim} chiều giữ {ratio:.3f} phương sai", flush=True)
    np.savez(out / "pca.npz", mean=mean.cpu().numpy(), comps=comps.cpu().numpy(), explained=ratio)
    del X, Xc, feats

    # ---- nhúng toàn bộ ----
    t0, done, last = time.time(), 0, 0.0
    for b in batches(items):
        hs = run([(p, seqs[p][s:e]) for p, s, e, _, _ in b])
        for (p, s, e, lo, hi), h in zip(b, hs):
            z = ((h - mean) @ comps).half().cpu().numpy()
            o = offs[p][0]
            arr[o + lo:o + hi] = z[lo - s:hi - s]
        done += len(b)
        if time.time() - last > 60 or done == len(items):
            last = time.time()
            print(f"   {done:,}/{len(items):,} khối ({time.time() - t0:.0f}s)", flush=True)
    arr.flush()
    ok = np.isfinite(np.asarray(arr[::997])).all()
    assert ok, "embedding có NaN/inf"
    os.replace(out_tmp, out / "ctx_emb.npy")
    if out != d and (d / "ctx_start.npy").exists():
        shutil.copy2(d / "ctx_start.npy", out / "ctx_start.npy")
    print(f"xong: {total:,} residue x {a.dim} -> {out / 'ctx_emb.npy'} ({(time.time() - t0) / 60:.1f} phút)")


if __name__ == "__main__":
    main()
