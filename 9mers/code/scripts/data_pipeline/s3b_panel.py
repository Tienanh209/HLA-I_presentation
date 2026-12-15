# -*- coding: utf-8 -*-
"""
s3b_panel.py - Giai đoạn 1 của scope S2: ĐO dữ liệu và dựng panel allele (phương pháp B).

Chạy sau s2_proteins (cần ligands_all.csv.gz, protein_map.csv.gz) và, nếu có, sau s3_select
(cần protein_split.csv để đo số dương test mỗi allele).

Script KHÔNG chọn ngưỡng theo kết quả mô hình (chưa có mô hình nào). Mọi ngưỡng là tham số,
bảng đếm in ra để người dùng chốt, đúng mục 8 của phase3-scope-final-s2.md.

Sáu phép đo (mục 8 của scope):
  M1  số dương mono-allelic 9-mer theo allele và theo nghiên cứu; số allele đạt từng ngưỡng
  M2  tỉ lệ dương map được vào proteome (cờ has_parent)
  M3  số dương test mỗi allele sau split theo cụm protein (cần protein_split.csv)
  M4  phân bố khoảng cách lân cận; độ ổn định theo ngưỡng cụm
  M5  tương quan d_seq - d_motif
  M6  chồng lấp tập dương với dữ liệu công khai của công cụ ngoài (cần --external)

Ra (thư mục --out):
  panel_allele_table.csv   bảng allele bắt buộc (locus, cụm, loại lân cận, n_pos, ...)
  panel_thresholds.csv     M1: số allele đạt từng tổ hợp ngưỡng
  panel_dseq.csv           ma trận d_seq của allele đủ điều kiện
  panel_dmotif.csv         ma trận d_motif
  panel_clusters.csv       cụm ở nhiều ngưỡng
  panel_report.txt         báo cáo đọc được
  panel_meta.json          tham số, hash đầu vào, ngày chạy

Ví dụ:
  python s3b_panel.py --interim datasets/interim --final datasets/final \
      --hla-fasta datasets/raw/hla_prot.fasta --out datasets/final/panel
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import re
import sys
import time
import urllib.request

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.stats import spearmanr

AA = "ACDEFGHIKLMNPQRSTVWY"
# 34 vị trí pseudosequence của NetMHCpan (đánh số trên chuỗi trưởng thành, tính từ motif GSHSMRY)
POS34 = [7, 9, 24, 45, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84, 95, 97, 99, 114,
         116, 118, 143, 147, 150, 152, 156, 158, 159, 163, 167, 171]
A0201_PSEUDO = "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"      # giá trị NetMHCpan đã biết, để tự kiểm
HLA_FASTA_URL = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/hla_prot.fasta"


def log(m):
    print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)


def sha(path, n=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(n)
            if not b:
                break
            h.update(b)
    return h.hexdigest()[:16]


# --------------------------------------------------------------------------- #
# pseudosequence
# --------------------------------------------------------------------------- #
def load_pseudoseqs(fasta: str, alleles: list[str]) -> dict[str, str]:
    """Pseudosequence 34 residue cho từng allele 4 chữ số (bản ghi đầu tiên của allele đó).

    Cùng cách làm với s6_experiments.py để hai bước khớp nhau.
    """
    seqs, name = {}, None
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line.split()[1]
                seqs[name] = []
            elif name:
                seqs[name].append(line.strip())
    seqs = {k: "".join(v) for k, v in seqs.items()}
    names = list(seqs)
    out = {}
    for al in alleles:
        a = al.replace("HLA-", "")
        k = [n for n in names if n.startswith(a + ":") or n == a]
        if not k:
            continue
        s = seqs[k[0]]
        m = re.search(r"[GC]S[HR]S[MR]RY", s)
        if m is None:
            continue
        try:
            out[al] = "".join(s[m.start() + p - 1] for p in POS34)
        except IndexError:
            continue
    ref = out.get("HLA-A*02:01")
    if ref and ref != A0201_PSEUDO:
        log(f"CẢNH BÁO: pseudosequence A*02:01 = {ref}, khác giá trị NetMHCpan {A0201_PSEUDO}")
    return out


def hamming_matrix(seqs: list[str]) -> np.ndarray:
    arr = np.array([[ord(c) for c in s] for s in seqs], dtype=np.int16)
    return (arr[:, None, :] != arr[None, :, :]).sum(-1).astype(float)


# --------------------------------------------------------------------------- #
# motif
# --------------------------------------------------------------------------- #
def pfm(peps: list[str], pseudo: float = 1.0) -> np.ndarray:
    """Ma trận tần suất 9x20 (có pseudocount Laplace)."""
    idx = {a: i for i, a in enumerate(AA)}
    m = np.full((9, 20), pseudo, dtype=float)
    for p in peps:
        for j, c in enumerate(p):
            m[j, idx[c]] += 1
    return m / m.sum(1, keepdims=True)


def js_distance(p: np.ndarray, q: np.ndarray) -> float:
    """sqrt(JSD) trung bình trên 9 vị trí (log2, nằm trong [0,1])."""
    m = 0.5 * (p + q)
    kl = lambda a, b: (a * (np.log2(a) - np.log2(b))).sum(1)
    jsd = 0.5 * kl(p, m) + 0.5 * kl(q, m)
    return float(np.sqrt(np.clip(jsd, 0, None)).mean())


# --------------------------------------------------------------------------- #
# lọc dữ liệu
# --------------------------------------------------------------------------- #
def load_positives(interim: str, max_tier: int, length: int):
    agg = pd.read_csv(f"{interim}/ligands_all.csv.gz", dtype={"pmids": str})
    n0 = len(agg)
    p = agg[(agg.length == length) & (agg.n_pos > 0) & (agg.conflict == 0)
            & (agg.tier_pos_min <= max_tier)]
    n1 = len(p)
    p = p[(p.allele_resolution == "four_digit") & (p.human_hla == 1)].copy()
    log(f"ligands_all: {n0:,} dòng -> {n1:,} dương {length}-mer tier<={max_tier} không xung đột "
        f"-> {len(p):,} có allele 4 chữ số người, {p.allele.nunique()} allele")
    pmap = pd.read_csv(f"{interim}/protein_map.csv.gz")
    pm = pmap[pmap.length == length]
    parent = set(pm.peptide)
    p["has_parent"] = p.peptide.isin(parent).astype(int)
    return p, pm


def per_allele(p: pd.DataFrame) -> pd.DataFrame:
    ex = p[["allele", "pmids"]].assign(pmid=p.pmids.fillna("").str.split(";")).explode("pmid")
    ex = ex[ex.pmid != ""]
    cnt = ex.groupby(["allele", "pmid"]).size()
    t = p.groupby("allele").size().rename("n_pos").to_frame()
    t["locus"] = t.index.str.extract(r"HLA-([ABC])\*", expand=False).values
    t["n_studies"] = cnt.groupby("allele").size().reindex(t.index).fillna(0).astype(int)
    t["top_study_share"] = (cnt.groupby("allele").max() / t.n_pos).reindex(t.index).round(3)
    t["n_has_parent"] = p.groupby("allele").has_parent.sum().reindex(t.index).astype(int)
    t["frac_has_parent"] = (t.n_has_parent / t.n_pos).round(3)
    return t.sort_values("n_pos", ascending=False)


def threshold_grid(t: pd.DataFrame, pos_th, st_th, share_th) -> pd.DataFrame:
    rows = []
    for a, b, c in itertools.product(pos_th, st_th, share_th):
        ok = (t.n_pos >= a) & (t.n_studies >= b) & (t.top_study_share <= c)
        rows.append(dict(min_pos=a, min_studies=b, max_top_share=c, n_alleles=int(ok.sum()),
                         n_A=int((ok & (t.locus == "A")).sum()), n_B=int((ok & (t.locus == "B")).sum()),
                         n_C=int((ok & (t.locus == "C")).sum()), n_pos_total=int(t.n_pos[ok].sum())))
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# cụm, loại lân cận
# --------------------------------------------------------------------------- #
def cluster_levels(D: np.ndarray, names: list[str], cuts) -> pd.DataFrame:
    if len(names) < 2:
        return pd.DataFrame({"allele": names})
    Z = linkage(squareform(D, checks=False), method="average")
    out = pd.DataFrame({"allele": names})
    for c in cuts:
        out[f"cl_{c}"] = fcluster(Z, t=c, criterion="distance")
    return out


def ari(a, b) -> float:
    """Adjusted Rand index viết tay (tránh phụ thuộc sklearn)."""
    a, b = np.asarray(a), np.asarray(b)
    n = len(a)
    ct = pd.crosstab(a, b).values.astype(float)
    comb = lambda x: x * (x - 1) / 2
    s_ij = comb(ct).sum()
    s_a, s_b = comb(ct.sum(1)).sum(), comb(ct.sum(0)).sum()
    exp = s_a * s_b / comb(n) if n > 1 else 0
    mx = 0.5 * (s_a + s_b)
    return float((s_ij - exp) / (mx - exp)) if mx != exp else 1.0


def neighbour_type(nn: pd.Series, twin_max: float, iso_min: float) -> pd.Series:
    return pd.Series(np.where(nn <= twin_max, "twin", np.where(nn >= iso_min, "isolated", "intermediate")),
                     index=nn.index)


def pick_panel(tab: pd.DataFrame, cl_col: str, n_extra: int) -> pd.Series:
    """Chọn theo SỐ ĐẾM, không theo kết quả mô hình.
    core = allele nhiều dương nhất của mỗi cụm; extra = thêm n_extra allele từ các cụm lớn nhất;
    cuối cùng bảo đảm có đủ ba locus."""
    role = pd.Series("", index=tab.index)
    for _, g in tab.groupby(cl_col):
        role[g.n_pos.idxmax()] = "core"
    big = tab.groupby(cl_col).size().sort_values(ascending=False).index
    added = 0
    for c in big:
        if added >= n_extra:
            break
        g = tab[(tab[cl_col] == c) & (role == "")].sort_values("n_pos", ascending=False)
        if len(g) and (tab[cl_col] == c).sum() >= 3:
            role[g.index[0]] = "extra"
            added += 1
    for loc in "ABC":
        if not ((role != "") & (tab.locus == loc)).any():
            g = tab[tab.locus == loc]
            if len(g):
                role[g.n_pos.idxmax()] = "core"
    return role


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--interim", required=True)
    ap.add_argument("--final", default=None, help="thư mục có protein_split.csv (tuỳ chọn, cho M3)")
    ap.add_argument("--hla-fasta", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--length", type=int, default=9)
    ap.add_argument("--max-tier", type=int, default=1, help="1 = chỉ mono-allelic (S2)")
    ap.add_argument("--min-pos", type=int, default=500)
    ap.add_argument("--min-studies", type=int, default=5)
    ap.add_argument("--max-top-share", type=float, default=0.8)
    ap.add_argument("--cuts", default="2,3,5,8,12", help="ngưỡng cụm d_seq, cách nhau dấu phẩy")
    ap.add_argument("--main-cut", type=float, default=5.0)
    ap.add_argument("--twin-max", type=float, default=2.0, help="twin: nn_dseq <= giá trị này")
    ap.add_argument("--iso-min", type=float, default=6.0, help="isolated: nn_dseq >= giá trị này")
    ap.add_argument("--cap", type=int, default=5000, help="trần dương mỗi allele khi train (tham số, ghi vào cột)")
    ap.add_argument("--single-study-share", type=float, default=0.7, help="cờ dominated_by_one_study")
    ap.add_argument("--sl-studies", type=int, default=10, help="shortlist: số nghiên cứu tối thiểu")
    ap.add_argument("--sl-test", type=int, default=100, help="shortlist: số dương test tối thiểu (nếu có M3)")
    ap.add_argument("--n-extra", type=int, default=2)
    ap.add_argument("--external", nargs="*", default=[], help="file csv/tsv có cột peptide (M6)")
    ap.add_argument("--download-fasta", action="store_true")
    a = ap.parse_args(argv)

    os.makedirs(a.out, exist_ok=True)
    if not os.path.exists(a.hla_fasta):
        if not a.download_fasta:
            sys.exit(f"thiếu {a.hla_fasta}; thêm --download-fasta (cần mạng) hoặc tải tay")
        os.makedirs(os.path.dirname(a.hla_fasta) or ".", exist_ok=True)
        urllib.request.urlretrieve(HLA_FASTA_URL, a.hla_fasta)

    R = []                                              # dòng báo cáo
    say = lambda s="": (R.append(s), print(s))

    p, pm = load_positives(a.interim, a.max_tier, a.length)
    t = per_allele(p)

    # ---- M2: map vào proteome ---- #
    n_pos, n_par = len(p), int(p.has_parent.sum())
    say("=" * 78)
    say("M2  Dương map được vào proteome (cờ has_parent)")
    say(f"    {n_par:,}/{n_pos:,} cặp (peptide, allele) = {n_par / max(n_pos, 1):.1%}"
        f"; peptide unique {p[p.has_parent == 1].peptide.nunique():,}/{p.peptide.nunique():,}")
    low = t[t.frac_has_parent < 0.6]
    if len(low):
        say(f"    allele có <60% dương map được: {low.index.tolist()}  (bias nguồn, xem trước khi dùng N2/ngữ cảnh)")

    # ---- M1 ---- #
    grid = threshold_grid(t, [100, 200, 500, 1000, 2000], [1, 2, 3, 5, 10], [0.5, 0.8, 1.0])
    grid.to_csv(f"{a.out}/panel_thresholds.csv", index=False)
    say("=" * 78)
    say(f"M1  {len(t)} allele 4 chữ số có dương tier<={a.max_tier}. Số allele đạt ngưỡng (đủ cả 3 điều kiện):")
    piv = grid[grid.max_top_share == 0.8].pivot(index="min_pos", columns="min_studies", values="n_alleles")
    say("    (max_top_share = 0.8; hàng = min_pos, cột = min_studies)")
    say("    " + piv.to_string().replace("\n", "\n    "))
    say(f"    Phân bố n_pos: " + ", ".join(f"p{q}={int(t.n_pos.quantile(q / 100))}" for q in (10, 25, 50, 75, 90)))
    ok = (t.n_pos >= a.min_pos) & (t.n_studies >= a.min_studies) & (t.top_study_share <= a.max_top_share)
    elig = t[ok].copy()
    drop_share = t[(t.n_pos >= a.min_pos) & (t.n_studies >= a.min_studies) & (t.top_study_share > a.max_top_share)]
    say(f"    Ngưỡng đang dùng: n_pos>={a.min_pos}, n_studies>={a.min_studies}, top_share<={a.max_top_share}"
        f" -> {len(elig)} allele (A {int((elig.locus == 'A').sum())}, B {int((elig.locus == 'B').sum())}, "
        f"C {int((elig.locus == 'C').sum())})")
    if len(drop_share):
        say(f"    Bị loại chỉ vì top_study_share: " + ", ".join(
            f"{i} ({r.top_study_share})" for i, r in drop_share.iterrows()))
    if len(elig) < 8:
        say("    CẢNH BÁO: dưới 8 allele đủ điều kiện. Panel B (3 loại lân cận x 3 locus) sẽ không dựng được; "
            "hạ ngưỡng theo bảng trên hoặc ghi giới hạn. Không chọn lại tiêu chí theo kết quả mô hình.")

    # ---- pseudoseq, d_seq ---- #
    ps = load_pseudoseqs(a.hla_fasta, list(elig.index))
    miss = [x for x in elig.index if x not in ps]
    if miss:
        say(f"    CẢNH BÁO: không dựng được pseudosequence cho {miss}; bỏ khỏi panel")
    elig = elig.loc[[x for x in elig.index if x in ps]].copy()
    names = list(elig.index)
    if len(names) < 3:
        elig.to_csv(f"{a.out}/panel_allele_table.csv")
        open(f"{a.out}/panel_report.txt", "w").write("\n".join(R) + "\n")
        say("Dừng: quá ít allele để gom cụm.")
        return 1
    Dseq = hamming_matrix([ps[x] for x in names])
    pd.DataFrame(Dseq, index=names, columns=names).to_csv(f"{a.out}/panel_dseq.csv")
    off = Dseq + np.diag([np.inf] * len(names))
    elig["nn_allele"] = [names[i] for i in off.argmin(1)]
    elig["nn_dseq"] = off.min(1)

    # ---- d_motif ---- #
    pos_by = {x: p[p.allele == x].peptide.drop_duplicates().tolist() for x in names}
    M = {x: pfm(v) for x, v in pos_by.items()}
    pooled = pfm(sum(pos_by.values(), []))
    Dmot = np.zeros((len(names), len(names)))
    for i, j in itertools.combinations(range(len(names)), 2):
        Dmot[i, j] = Dmot[j, i] = js_distance(M[names[i]], M[names[j]])
    pd.DataFrame(Dmot, index=names, columns=names).to_csv(f"{a.out}/panel_dmotif.csv")
    elig["d_motif_pooled"] = [js_distance(M[x], pooled) for x in names]
    offm = Dmot + np.diag([np.inf] * len(names))
    elig["nn_dmotif"] = offm.min(1)
    elig["d_motif_to_nn_dseq"] = [Dmot[i, names.index(elig.nn_allele.iloc[i])] for i in range(len(names))]

    # ---- M5 ---- #
    iu = np.triu_indices(len(names), 1)
    rho, pv = spearmanr(Dseq[iu], Dmot[iu])
    say("=" * 78)
    say(f"M5  Tương quan d_seq - d_motif trên {len(iu[0]):,} cặp allele: Spearman rho = {rho:.3f} (p = {pv:.2g})")
    agree = np.mean([names[offm[i].argmin()] == elig.nn_allele.iloc[i] for i in range(len(names))])
    say(f"    Láng giềng gần nhất theo d_seq trùng láng giềng gần nhất theo d_motif: {agree:.0%} số allele")
    pair = pd.DataFrame({"dseq": Dseq[iu], "dmot": Dmot[iu]})
    pair["bin"] = pd.cut(pair.dseq, [-0.1, 2, 5, 10, 20, 40])
    say("    d_motif trung vị theo khoảng d_seq (n cặp):")
    for b, g in pair.groupby("bin", observed=True):
        say(f"      d_seq {str(b):<10} median d_motif = {g.dmot.median():.3f}   (n = {len(g)})")
    far = elig.sort_values("d_motif_pooled", ascending=False)
    say("    Allele xa motif chung nhất (d_motif_pooled): " + ", ".join(
        f"{i} {r.d_motif_pooled:.2f}" for i, r in far.head(5).iterrows()))

    # ---- M4: cụm, độ ổn định, loại lân cận ---- #
    cuts = [float(c) for c in a.cuts.split(",")]
    cl = cluster_levels(Dseq, names, cuts)
    cl.to_csv(f"{a.out}/panel_clusters.csv", index=False)
    say("=" * 78)
    say("M4  Gom cụm theo d_seq (average linkage). Số cụm theo ngưỡng:")
    for c in cuts:
        s = cl[f"cl_{c}"].value_counts()
        say(f"      cắt {c:>4}: {len(s):>3} cụm | lớn nhất {int(s.max())} allele | cụm đơn {int((s == 1).sum())}")
    cols = [f"cl_{c}" for c in cuts]
    say("    Độ ổn định (ARI giữa hai ngưỡng liền kề): " + ", ".join(
        f"{cuts[i]}->{cuts[i + 1]}: {ari(cl[cols[i]], cl[cols[i + 1]]):.2f}" for i in range(len(cuts) - 1)))
    if a.main_cut not in cuts:
        sys.exit("--main-cut phải nằm trong --cuts")
    elig["cluster"] = cl.set_index("allele")[f"cl_{a.main_cut}"].reindex(elig.index).values
    elig["cluster_size"] = elig.groupby("cluster").n_pos.transform("size")

    tw, iso = a.twin_max, a.iso_min
    elig["neighbour_type"] = neighbour_type(elig.nn_dseq, tw, iso)
    say(f"    Khoảng cách tới láng giềng gần nhất (nn_dseq): "
        + ", ".join(f"p{q}={elig.nn_dseq.quantile(q / 100):.0f}" for q in (0, 25, 50, 75, 100)))
    say(f"    Loại lân cận (twin <= {tw:g}, isolated >= {iso:g}, còn lại intermediate): "
        + ", ".join(f"{k} {v}" for k, v in elig.neighbour_type.value_counts().items()))
    ident = {x: [names[j] for j in np.where(Dseq[i] == 0)[0] if j != i] for i, x in enumerate(names)}
    elig["identical_pseudoseq_with"] = [";".join(ident[x]) for x in elig.index]
    pairs = sorted({tuple(sorted([x, y])) for x in names for y in ident[x]})
    if pairs:
        say("    Cặp TRÙNG pseudosequence (d_seq = 0; mô hình dùng pseudosequence không phân biệt được; "
            "loại khỏi phép 'đúng allele vs sai allele' và khỏi allele âm NA): "
            + "; ".join(f"{x} / {y}" for x, y in pairs))
    elig["dominated_by_one_study"] = (elig.top_study_share > a.single_study_share).astype(int)
    elig["n_pos_capped"] = elig.n_pos.clip(upper=a.cap)
    say(f"    Cờ dominated_by_one_study (top_share > {a.single_study_share}): "
        f"{int(elig.dominated_by_one_study.sum())}/{len(elig)} allele; "
        f"trần dương khi train = {a.cap} (ảnh hưởng {int((elig.n_pos > a.cap).sum())} allele)")
    # allele bị loại vì top_share nhưng đủ dữ liệu: chỉ dùng cho train, không đánh giá
    trn = t[(t.n_pos >= a.min_pos) & (t.n_studies >= a.min_studies) & (t.top_study_share > a.max_top_share)].copy()
    trn["use"] = "train_only_single_study"
    trn.to_csv(f"{a.out}/panel_train_only.csv")
    say(f"    {len(trn)} allele đủ dữ liệu nhưng top_share > {a.max_top_share}: chỉ train, ghi ở panel_train_only.csv")

    elig["role"] = pick_panel(elig, "cluster", a.n_extra)

    # ---- M3 ---- #
    sp_path = f"{a.final}/protein_split.csv" if a.final else None
    if sp_path and os.path.exists(sp_path):
        sp = pd.read_csv(sp_path)
        pp = p[p.allele.isin(names)].merge(pm[["peptide", "protein"]].drop_duplicates("peptide"), on="peptide")
        pp["split"] = pp.protein.map(sp.set_index("protein").split)
        c3 = pp.groupby(["allele", "split"]).size().unstack(fill_value=0)
        for k in ("train", "val", "test"):
            if k not in c3:
                c3[k] = 0
        elig = elig.join(c3[["train", "val", "test"]].add_prefix("n_"), how="left").fillna({"n_train": 0, "n_val": 0, "n_test": 0})
        say("=" * 78)
        say("M3  Dương theo allele sau split cụm protein (chỉ allele đủ điều kiện):")
        say(f"    allele có test >= 50 dương: {int((elig.n_test >= 50).sum())}/{len(elig)};"
            f" >= 100: {int((elig.n_test >= 100).sum())}; >= 200: {int((elig.n_test >= 200).sum())}")
        say(f"    test mỗi allele: trung vị {elig.n_test.median():.0f}, nhỏ nhất {int(elig.n_test.min())}")
        tiny = elig[elig.n_test < 50]
        if len(tiny):
            say("    Allele test < 50 (kết luận theo allele sẽ rất nhiễu): " + ", ".join(tiny.index.tolist()))
    else:
        say("=" * 78)
        say("M3  BỎ QUA: chưa có protein_split.csv (chạy s3_select trước, hoặc truyền --final)")

    # ---- shortlist theo SỐ ĐẾM (không theo kết quả mô hình) ---- #
    ok_sl = (elig.n_studies >= a.sl_studies) & (elig.identical_pseudoseq_with == "")
    if "n_test" in elig:
        ok_sl &= elig.n_test >= a.sl_test
    elig["shortlist_strict"] = ok_sl.astype(int)
    say("=" * 78)
    say(f"Shortlist chặt (n_studies>={a.sl_studies}"
        + (f", n_test>={a.sl_test}" if "n_test" in elig else "") + ", pseudosequence không trùng):")
    for nm in ("twin", "intermediate", "isolated"):
        g = elig[(elig.neighbour_type == nm) & (elig.shortlist_strict == 1)]
        say(f"    {nm:<13}({len(g):>2}): {', '.join(g.index) or '-'}")
    say("    Với k-fold theo cụm protein, điều kiện n_test được nới khoảng k-1 lần; giữ allele ít dương ở lại.")

    # ---- M6 ---- #
    if a.external:
        say("=" * 78)
        say("M6  Chồng lấp tập dương với dữ liệu công khai của công cụ ngoài (theo peptide):")
        mine = set(p[p.allele.isin(names)].peptide)
        for f in a.external:
            sep = "\t" if f.endswith((".tsv", ".tsv.gz", ".txt")) else ","
            d = pd.read_csv(f, sep=sep, low_memory=False)
            col = next((c for c in d.columns if c.lower() in ("peptide", "sequence")), None)
            if col is None:
                say(f"    {os.path.basename(f)}: không thấy cột peptide")
                continue
            ext = set(d[col].astype(str).str.upper())
            say(f"    {os.path.basename(f)}: {len(mine & ext):,}/{len(mine):,} = {len(mine & ext) / len(mine):.1%}")
    else:
        say("=" * 78)
        say("M6  BỎ QUA: chưa cung cấp --external (chạy trên Colab với file train của NetMHCpan/MHCflurry/BigMHC)")

    # ---- ghi ---- #
    keep = ["locus", "cluster", "cluster_size", "neighbour_type", "n_pos", "n_pos_capped", "n_studies",
            "top_study_share", "dominated_by_one_study", "identical_pseudoseq_with", "shortlist_strict",
            "frac_has_parent", "nn_allele", "nn_dseq", "d_motif_to_nn_dseq", "nn_dmotif", "d_motif_pooled", "role"]
    keep += [c for c in ("n_train", "n_val", "n_test") if c in elig]
    elig[keep].sort_values(["locus", "cluster", "n_pos"], ascending=[True, True, False]).to_csv(
        f"{a.out}/panel_allele_table.csv")
    meta = dict(args=vars(a), n_eligible=len(elig), when=time.strftime("%Y-%m-%d %H:%M:%S"),
                sha_ligands=sha(f"{a.interim}/ligands_all.csv.gz"), sha_hla_fasta=sha(a.hla_fasta),
                spearman_dseq_dmotif=float(rho), twin_max=tw, iso_min=iso)
    json.dump(meta, open(f"{a.out}/panel_meta.json", "w"), indent=1, default=str)
    open(f"{a.out}/panel_report.txt", "w").write("\n".join(R) + "\n")
    say("=" * 78)
    say(f"Đã ghi vào {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
