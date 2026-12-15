# -*- coding: utf-8 -*-
"""
s2_proteins.py — gắn mỗi peptide dương vào protein nguồn và dựng ĐƠN VỊ CHIA TẬP.

Chia tập theo protein chỉ chặn được rò rỉ nếu xử lý hai thứ:

  1. Một peptide có thể khớp NHIỀU protein. Nếu các protein đó rơi vào hai tập
     khác nhau thì peptide nằm ở cả hai. Xử lý: union-find, gộp mọi protein cùng
     chứa một peptide dương vào một thành phần.

  2. Hai protein khác accession nhưng tương đồng cao (paralog, isoform) vẫn rò rỉ.
     Xử lý: gom cụm ở ngưỡng 30% identity bằng MMseqs2 hoặc CD-HIT, rồi gộp cụm
     vào thành phần.

Đơn vị chia tập cuối cùng là `group_id`, không phải protein.

Chạy MỘT LẦN, vài phút.

Ra (trong datasets/interim/):
  protein_map.csv.gz    peptide -> protein nguồn, vị trí, flanking
  protein_table.csv     protein -> số ligand, thành phần, cụm, group_id
  cluster_report.json   công cụ đã dùng, số cụm, thành phần lớn nhất
  s2.done.json
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict

import pandas as pd

from config import dirs, is_done, make_cfg, mark_done, read_fasta


# =========================================================================== #
#  Union-find
# =========================================================================== #

class UF:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


# =========================================================================== #
#  Gom cụm tương đồng
# =========================================================================== #

def ensure_tool(want: str) -> str | None:
    """Trả về tên công cụ dùng được: 'mmseqs', 'cd-hit' hoặc None."""
    order = {"auto": ["mmseqs", "cd-hit"], "mmseqs": ["mmseqs"],
             "cdhit": ["cd-hit"], "none": []}[want]
    for t in order:
        if shutil.which(t):
            return t
    for t, pkg in [("mmseqs", "mmseqs2"), ("cd-hit", "cd-hit")]:
        if t not in order:
            continue
        print(f"   thử cài {pkg} ...")
        try:
            subprocess.run(["apt-get", "install", "-y", "-qq", pkg],
                           check=True, capture_output=True, timeout=600)
        except Exception as e:                                 # noqa: BLE001
            print(f"   không cài được {pkg}: {type(e).__name__}")
            continue
        if shutil.which(t):
            return t
    return None


def cluster_proteins(ids, seqs, tool, identity, coverage) -> dict:
    """Trả về {accession: id_cụm}. Protein không được gom thì mỗi cái một cụm."""
    tmp = tempfile.mkdtemp(prefix="clust_")
    fa = f"{tmp}/in.fasta"
    with open(fa, "w") as f:
        for a, s in zip(ids, seqs):
            f.write(f">{a}\n{s}\n")
    rep = {}
    try:
        if tool == "mmseqs":
            subprocess.run(["mmseqs", "easy-cluster", fa, f"{tmp}/res", f"{tmp}/t",
                            "--min-seq-id", str(identity), "-c", str(coverage),
                            "--cov-mode", "1", "-v", "0"],
                           check=True, capture_output=True, timeout=3600)
            for line in open(f"{tmp}/res_cluster.tsv"):
                r, m = line.split()
                rep[m] = r
        elif tool == "cd-hit":
            # CD-HIT không tin cậy dưới 0.4; nâng ngưỡng và ghi lại điều đó
            c = max(0.4, identity)
            n = 2 if c < 0.5 else (3 if c < 0.6 else 5)
            subprocess.run(["cd-hit", "-i", fa, "-o", f"{tmp}/res", "-c", str(c),
                            "-n", str(n), "-aS", str(coverage), "-d", "0", "-M", "0"],
                           check=True, capture_output=True, timeout=3600)
            cur = None
            for line in open(f"{tmp}/res.clstr"):
                if line.startswith(">"):
                    cur = None
                    continue
                name = line.split(">")[1].split("...")[0].strip()
                if cur is None:
                    cur = name
                rep[name] = cur
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    for a in ids:
        rep.setdefault(a, a)
    return rep


# =========================================================================== #
#  main
# =========================================================================== #

def run(cfg: dict) -> pd.DataFrame:
    D = dirs(cfg)
    assert is_done(f"{D['interim']}/s1.done.json"), "Chưa chạy s1_collect"
    prov = json.load(open(f"{D['interim']}/provenance.json"))

    agg = pd.read_csv(f"{D['interim']}/ligands_all.csv.gz", dtype={"pmids": str})
    ids, seqs = read_fasta(prov["proteome_file"])
    idx_of = {a: i for i, a in enumerate(ids)}
    print(f"Proteome: {len(ids):,} protein | bảng ligand: {len(agg):,} cặp")

    # ------------- 1. map peptide dương vào proteome ------------- #
    print("\n== s2.1 Khớp chuỗi chính xác peptide dương vào proteome ==")
    want = {}
    for L in cfg["KEEP_LENGTHS"]:
        want[L] = set(agg.loc[(agg.n_pos > 0) & (agg.length == L), "peptide"])
    hits: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for pi, p in enumerate(seqs):
        n = len(p)
        for L, S in want.items():
            if not S or n < L:
                continue
            for i in range(n - L + 1):
                k = p[i:i + L]
                if k in S:
                    hits[k].append((pi, i))
        if pi % 4000 == 0:
            print(f"   {pi:,}/{len(seqs):,} protein", end="\r")
    for L, S in want.items():
        found = sum(1 for k in hits if len(k) == L)
        if S:
            print(f"   {L}-mer: {found:,}/{len(S):,} peptide dương tìm thấy trong proteome "
                  f"({100*found/len(S):.1f}%)")

    # ------------- 2. union-find trên protein dùng chung peptide ------------- #
    print("\n== s2.2 Gộp protein dùng chung peptide dương (union-find) ==")
    npro = {k: len({x[0] for x in h}) for k, h in hits.items()}
    ser = pd.Series(npro)
    print("   số protein mỗi peptide khớp:")
    for lo, hi in [(1, 1), (2, 2), (3, 5), (6, 10), (11, 50), (51, 10**9)]:
        n = int(((ser >= lo) & (ser <= hi)).sum())
        lab = f"{lo}" if lo == hi else (f"{lo}-{hi}" if hi < 10**9 else f">{lo-1}")
        print(f"      {lab:>6} protein: {n:>9,} peptide")
    cap = cfg["MAX_PROTEINS_PER_PEPTIDE"]
    promiscuous = {k for k, n in npro.items() if n > cap}
    print(f"   peptide 'lang thang' (> {cap} protein): {len(promiscuous):,} "
          f"-> KHÔNG gộp protein của chúng, và s3/s4 sẽ loại")

    uf = UF(len(ids))
    n_multi = 0
    for k, h in hits.items():
        if k in promiscuous:
            continue
        ps = sorted({x[0] for x in h})
        if len(ps) > 1:
            n_multi += 1
            for q in ps[1:]:
                uf.union(ps[0], q)
    print(f"   peptide gộp 2-{cap} protein: {n_multi:,}/{len(hits):,}")

    # ------------- 3. gom cụm tương đồng ------------- #
    print("\n== s2.3 Gom cụm tương đồng ==")
    with_lig = sorted({x[0] for h in hits.values() for x in h})
    print(f"   protein có ít nhất 1 ligand: {len(with_lig):,} (chỉ gom cụm trong nhóm này)")
    tool = ensure_tool(cfg["CLUSTER_TOOL"])
    creport = dict(tool=tool or "none", identity=cfg["CLUSTER_IDENTITY"],
                   coverage=cfg["CLUSTER_COVERAGE"], n_input=len(with_lig))
    if tool:
        print(f"   dùng {tool} ở ngưỡng {cfg['CLUSTER_IDENTITY']}")
        if tool == "cd-hit" and cfg["CLUSTER_IDENTITY"] < 0.4:
            creport["note"] = ("CD-HIT không tin cậy dưới 0.4; đã dùng 0.4. "
                               "Cài MMseqs2 nếu cần đúng ngưỡng 0.3.")
            print("   CẢNH BÁO:", creport["note"])
        rep = cluster_proteins([ids[i] for i in with_lig], [seqs[i] for i in with_lig],
                               tool, cfg["CLUSTER_IDENTITY"], cfg["CLUSTER_COVERAGE"])
        for a, r in rep.items():
            if a in idx_of and r in idx_of:
                uf.union(idx_of[a], idx_of[r])
        creport["n_clusters"] = len(set(rep.values()))
        print(f"   {len(with_lig):,} protein -> {creport['n_clusters']:,} cụm")
    else:
        creport["note"] = ("Không cài được MMseqs2 lẫn CD-HIT. Chia theo protein ID; "
                           "s4 sẽ báo cáo số 9-mer dùng chung giữa train và test.")
        print("   CẢNH BÁO:", creport["note"])

    # ------------- 4. group_id và cảnh báo thành phần khổng lồ ------------- #
    grp = {i: uf.find(i) for i in with_lig}
    sizes = pd.Series(list(grp.values())).value_counts()
    biggest = int(sizes.iloc[0]) if len(sizes) else 0
    frac = biggest / max(1, len(with_lig))
    creport.update(n_groups=int(len(sizes)), biggest_group=biggest, biggest_frac=round(frac, 4),
               max_proteins_per_peptide=cfg["MAX_PROTEINS_PER_PEPTIDE"],
               n_promiscuous=len(promiscuous))
    print(f"\n   {len(with_lig):,} protein -> {len(sizes):,} group; "
          f"group lớn nhất {biggest:,} protein ({100*frac:.1f}%)")
    print("   phân bố cỡ group:", 
          {f"{lo}-{hi}" if hi < 10**9 else f">{lo-1}": int(((sizes >= lo) & (sizes <= hi)).sum())
           for lo, hi in [(1, 1), (2, 5), (6, 20), (21, 100), (101, 10**9)]})
    if frac > cfg["WARN_COMPONENT_FRAC"]:
        print(f"   CẢNH BÁO: một group chiếm {100*frac:.1f}% pool. Chia tập sẽ rất lệch. "
              f"Xem lại ngưỡng gom cụm hoặc peptide khớp quá nhiều protein.")
    json.dump(creport, open(f"{D['interim']}/cluster_report.json", "w"), indent=1)

    # ------------- 5. xuất bảng ------------- #
    print("\n== s2.4 Xuất bảng ==")
    mrows = []
    for k, h in hits.items():
        ps = sorted({x[0] for x in h})
        pi0, i0 = h[0]
        s0 = seqs[pi0]
        mrows.append((k, len(k), len(ps), ";".join(ids[p] for p in ps[:25]),
                      ids[pi0], i0 + 1, s0[max(0, i0 - 5):i0], s0[i0 + len(k):i0 + len(k) + 5],
                      grp[pi0], int(k in promiscuous)))
    pmap = pd.DataFrame(mrows, columns=["peptide", "length", "n_proteins", "proteins",
                                        "protein", "pos_first", "n_flank", "c_flank",
                                        "group_id", "promiscuous"])
    pmap.to_csv(f"{D['interim']}/protein_map.csv.gz", index=False)

    nlig = defaultdict(lambda: defaultdict(int))
    for k, h in hits.items():
        if k in promiscuous:
            continue
        for pi in {x[0] for x in h}:
            nlig[pi][len(k)] += 1
    trows = []
    for pi in with_lig:
        if not nlig[pi]:
            continue
        r = dict(protein=ids[pi], aa_len=len(seqs[pi]), group_id=grp[pi],
                 n_pos_total=sum(nlig[pi].values()))
        for L in cfg["KEEP_LENGTHS"]:
            r[f"n_pos_{L}"] = nlig[pi].get(L, 0)
        trows.append(r)
    ptab = pd.DataFrame(trows).sort_values("n_pos_total", ascending=False)
    ptab.to_csv(f"{D['interim']}/protein_table.csv", index=False)

    Lhs = cfg["LENGTHS"]
    print(f"   protein_map: {len(pmap):,} peptide | protein_table: {len(ptab):,} protein")
    print(f"\nNgưỡng MIN_LIGANDS_PER_PROTEIN cho độ dài {Lhs} (bảng để chọn ở s3):")
    ptab["n_pos_sel"] = ptab[[f"n_pos_{L}" for L in Lhs]].sum(axis=1)
    col = "n_pos_sel"
    for thr in (1, 2, 3, 5, 10, 20, 50):
        sub = ptab[ptab[col] >= thr]
        print(f"   >= {thr:>3} ligand: {len(sub):>7,} protein | "
              f"{int(sub[col].sum()):>9,} peptide dương | "
              f"{sub.group_id.nunique():>7,} group")

    mark_done(f"{D['interim']}/s2.done.json", n_peptides=int(len(pmap)),
              n_proteins=int(len(ptab)), n_groups=int(len(sizes)), cluster_tool=tool or "none")
    print("\ns2 xong. Chạy tiếp s3_select.")
    return ptab


if __name__ == "__main__":
    run(make_cfg())
