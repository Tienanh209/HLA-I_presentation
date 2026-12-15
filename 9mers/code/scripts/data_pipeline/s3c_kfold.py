# -*- coding: utf-8 -*-
"""
s3c_kfold.py - chia K fold THEO CỤM PROTEIN cho Giai đoạn 1 (thay cho một tập test 600/200/200).

Vì sao: với một lần chia, trung vị chỉ ~93 dương test mỗi allele (8/41 allele có >=200). K-fold theo
cụm protein cho mỗi allele ~K lần số dương được đánh giá; mọi dương vẫn nằm trong đúng một fold,
và mọi allele/peptide của một cụm protein nằm cùng fold, nên không rò rỉ qua protein.

Đơn vị chia = group_id của s2 (đã gộp protein dùng chung peptide và protein tương đồng).
Cân bằng: greedy theo số dương của từng allele trong panel; thử nhiều seed và chọn seed có độ lệch
tối đa nhỏ nhất. Chọn seed CHỈ theo số đếm, không theo kết quả mô hình (scope S2, mục 5.5).

Dương không map được vào protein (has_parent = 0) không có cụm protein: KHÔNG đưa vào fold, ghi ở
kfold_unmapped.csv để dùng riêng (nhánh allele-free phụ), và báo cáo số lượng.

Ra (--out):
  kfold_groups.csv    group_id -> fold
  kfold_positives.csv (peptide, allele, protein, group_id, fold)
  kfold_counts.csv    số dương allele x fold
  kfold_unmapped.csv  dương không có protein nguồn
  kfold_report.txt

Ví dụ:
  python code/s3c_kfold.py --interim datasets/interim --panel datasets/final/panel/panel_allele_table.csv \
      --out datasets/final/kfold --k 5
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np
import pandas as pd


def h(seed, key):
    return int(hashlib.blake2b(f"{seed}|{key}".encode(), digest_size=8).hexdigest(), 16)


def assign_folds(C: pd.DataFrame, k: int, seed: int) -> pd.Series:
    """C: hàng = group_id, cột = allele, giá trị = số dương. Greedy theo tải tương đối."""
    tot = C.sum(axis=0).replace(0, 1).values.astype(float)
    target = tot / k
    order = sorted(C.index, key=lambda g: (-C.loc[g].sum() // 20, h(seed, g)))   # nhóm cỡ gần nhau xáo theo seed
    load = np.zeros((k, C.shape[1]))
    out = {}
    M = C.values.astype(float)
    pos = {g: i for i, g in enumerate(C.index)}
    for g in order:
        v = M[pos[g]]
        cost = [(((load[f] + v) / target) ** 2).sum() for f in range(k)]
        f = int(np.argmin(cost))
        load[f] += v
        out[g] = f
    return pd.Series(out)


def imbalance(C: pd.DataFrame, fold: pd.Series, k: int) -> float:
    cnt = C.groupby(fold.reindex(C.index).values).sum()
    cnt = cnt.reindex(range(k), fill_value=0)
    exp = C.sum(axis=0) / k
    dev = ((cnt - exp).abs() / exp.replace(0, np.nan)).fillna(0)
    return float(dev.values.max())


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--interim", required=True)
    ap.add_argument("--panel", required=True, help="panel_allele_table.csv từ s3b_panel.py")
    ap.add_argument("--out", required=True)
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--length", type=int, default=9)
    ap.add_argument("--max-tier", type=int, default=1)
    ap.add_argument("--n-seeds", type=int, default=50)
    ap.add_argument("--base-seed", type=int, default=20261213)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    R = []
    say = lambda s="": (R.append(s), print(s, flush=True))

    panel = pd.read_csv(a.panel, index_col=0)
    alleles = list(panel.index)
    agg = pd.read_csv(f"{a.interim}/ligands_all.csv.gz", dtype={"pmids": str})
    p = agg[(agg.length == a.length) & (agg.n_pos > 0) & (agg.conflict == 0) & (agg.tier_pos_min <= a.max_tier)
            & (agg.allele_resolution == "four_digit") & (agg.human_hla == 1) & (agg.allele.isin(alleles))]
    pm = pd.read_csv(f"{a.interim}/protein_map.csv.gz")
    pm = pm[pm.length == a.length][["peptide", "protein", "group_id"]].drop_duplicates("peptide")
    q = p.merge(pm, on="peptide", how="left")
    un = q[q.group_id.isna()]
    q = q[q.group_id.notna()].copy()
    q["group_id"] = q.group_id.astype(int)
    say("=" * 78)
    say(f"Dương của {len(alleles)} allele panel: {len(p):,} cặp; có protein nguồn {len(q):,} "
        f"({len(q) / max(len(p), 1):.1%}); không map được {len(un):,} (ghi kfold_unmapped.csv)")
    un[["peptide", "allele", "pmids"]].to_csv(f"{a.out}/kfold_unmapped.csv", index=False)

    C = q.groupby(["group_id", "allele"]).size().unstack(fill_value=0).reindex(columns=alleles, fill_value=0)
    gs = C.sum(axis=1).sort_values(ascending=False)
    say(f"{len(C):,} cụm protein; cụm lớn nhất {int(gs.iloc[0]):,} dương ({gs.iloc[0] / gs.sum():.1%} tổng); "
        f"top 5 cụm = {gs.iloc[:5].sum() / gs.sum():.1%}")
    if gs.iloc[0] / gs.sum() > 1 / a.k / 2:
        say("    CẢNH BÁO: một cụm chiếm hơn nửa kích thước một fold; fold sẽ lệch. Xem ngưỡng gom cụm của s2.")

    best, best_s, best_v = None, None, 9e9
    for i in range(a.n_seeds):
        s = a.base_seed + i
        f = assign_folds(C, a.k, s)
        v = imbalance(C, f, a.k)
        if v < best_v:
            best, best_s, best_v = f, s, v
    say(f"Thử {a.n_seeds} seed; chọn seed {best_s} (chỉ theo số đếm): độ lệch tối đa của một allele so với "
        f"kỳ vọng mỗi fold = {best_v:.1%}")
    fold = best
    pd.DataFrame({"group_id": fold.index, "fold": fold.values}).to_csv(f"{a.out}/kfold_groups.csv", index=False)
    q["fold"] = q.group_id.map(fold)
    q[["peptide", "allele", "protein", "group_id", "fold", "pmids"]].to_csv(f"{a.out}/kfold_positives.csv", index=False)

    cnt = q.groupby(["allele", "fold"]).size().unstack(fill_value=0).reindex(index=alleles, fill_value=0)
    cnt = cnt.reindex(columns=range(a.k), fill_value=0)
    cnt["total"] = cnt.sum(axis=1)
    cnt.to_csv(f"{a.out}/kfold_counts.csv")
    mn = cnt.drop(columns="total").min(axis=1)
    say("=" * 78)
    say(f"Dương mỗi allele mỗi fold: trung vị của (min qua fold) = {mn.median():.0f}; nhỏ nhất = {int(mn.min())}")
    say(f"    allele có mọi fold >= 30 dương: {int((mn >= 30).sum())}/{len(mn)}; >= 50: {int((mn >= 50).sum())}; "
        f">= 100: {int((mn >= 100).sum())}")
    low = mn[mn < 30]
    if len(low):
        say("    Allele có fold < 30 dương (AUPRC theo fold nhiễu; gộp fold khi báo cáo): " + ", ".join(low.index))

    # kiểm rò rỉ cấp peptide giữa các fold: 8-mer chung (tiền tố/hậu tố)
    pre = q.peptide.str[:8]
    suf = q.peptide.str[1:]
    sets = {f: (set(pre[q.fold == f]) | set(suf[q.fold == f])) for f in range(a.k)}
    rows = []
    for f in range(a.k):
        other = set().union(*[sets[g] for g in range(a.k) if g != f])
        m = q[q.fold == f]
        shared = (m.peptide.str[:8].isin(other) | m.peptide.str[1:].isin(other))
        rows.append((f, len(m), int(shared.sum())))
    say("=" * 78)
    say("Rò rỉ cấp peptide giữa fold (dương chia sẻ 8-mer với dương ở fold khác; báo cáo, gắn cờ để phân tích riêng):")
    for f, n, s in rows:
        say(f"    fold {f}: {n:,} dương, {s:,} chia sẻ 8-mer ({s / max(n, 1):.1%})")
    q["shares_8mer_other_fold"] = 0
    for f in range(a.k):
        other = set().union(*[sets[g] for g in range(a.k) if g != f])
        idx = q.fold == f
        q.loc[idx, "shares_8mer_other_fold"] = (q.loc[idx, "peptide"].str[:8].isin(other)
                                                | q.loc[idx, "peptide"].str[1:].isin(other)).astype(int)
    q[["peptide", "allele", "protein", "group_id", "fold", "shares_8mer_other_fold", "pmids"]].to_csv(
        f"{a.out}/kfold_positives.csv", index=False)

    json.dump(dict(k=a.k, seed=best_s, max_dev=best_v, n_groups=len(C), when=time.strftime("%F %T"),
                   alleles=alleles), open(f"{a.out}/kfold_meta.json", "w"), indent=1)
    open(f"{a.out}/kfold_report.txt", "w").write("\n".join(R) + "\n")
    say(f"Đã ghi vào {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
