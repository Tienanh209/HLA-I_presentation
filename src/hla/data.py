# -*- coding: utf-8 -*-
"""Dữ liệu: nạp dataset.csv.gz, giới hạn trong pool cache, pseudosequence, và các tập train/val/test."""
from __future__ import annotations

import re
import zlib
import os

import numpy as np
import pandas as pd

AAS = "ACDEFGHIKLMNPQRSTVWY"
L = 9
# 34 vị trí rãnh HLA của NetMHCpan (đánh số theo chuỗi IPD-IMGT/HLA)
POS34 = [7, 9, 24, 45, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84, 95, 97, 99, 114, 116, 118,
         143, 147, 150, 152, 156, 158, 159, 163, 167, 171]
A02_PSEUDO = "YFAMYGEKVAHTHVDTLYVRYHYYTWAVLAYTWY"

_LUT = np.full(256, 20, dtype=np.int8)
for _i, _a in enumerate(AAS):
    _LUT[ord(_a)] = _i


def encode(strs, n):
    """Danh sách chuỗi cùng độ dài n -> mảng (len, n) mã 0..19 (20 = lạ)."""
    return _LUT[np.frombuffer("".join(strs).encode(), dtype=np.uint8)].reshape(len(strs), n)


# ---- đầu vào độ dài biến thiên (mạng gine / vgat, src/hla/gine.py) ----
# Mỗi hàng là 22 số nguyên: [0:11] core (đệm bên phải), [11:16] flank N (5 aa ngay trước peptide, đệm bên trái),
# [16:21] flank C (5 aa ngay sau peptide, đệm bên phải), [21] độ dài peptide. Mã 0..19 acid amin, 20 lạ (X...), 21 = đệm / thiếu.
LMAX, NFL, PAD = 11, 5, 21
VCOLS = LMAX + 2 * NFL + 1
_LUTV = np.full(256, 20, dtype=np.int8)
for _i, _a in enumerate(AAS):
    _LUTV[ord(_a)] = _i
_LUTV[0] = _LUTV[ord(" ")] = PAD


def _mat(strs, width):
    """Chuỗi (độ dài <= width, đã đệm khoảng trắng hoặc không) -> (n, width) mã theo _LUTV; ký tự thiếu = PAD."""
    a = np.array(list(strs), dtype=f"S{width}")
    return _LUTV[a.view(np.uint8).reshape(len(a), width)]


def encode_var(peps, n_flank=None, c_flank=None):
    """peptide (8-11 aa) và flank 5 aa mỗi đầu (có thể thiếu) -> (n, 22) int8 theo bố cục trên."""
    peps = pd.Series(list(peps), dtype="object")
    n = len(peps)
    nf = pd.Series([""] * n) if n_flank is None else pd.Series(list(n_flank), dtype="object").fillna("").astype(str)
    cf = pd.Series([""] * n) if c_flank is None else pd.Series(list(c_flank), dtype="object").fillna("").astype(str)
    out = np.empty((n, VCOLS), dtype=np.int8)
    out[:, :LMAX] = _mat(peps.values, LMAX)
    out[:, LMAX:LMAX + NFL] = _mat(nf.str[-NFL:].str.rjust(NFL).values, NFL)
    out[:, LMAX + NFL:LMAX + 2 * NFL] = _mat(cf.str[:NFL].str.ljust(NFL).values, NFL)
    out[:, -1] = peps.str.len().values
    return out


class Dataset:
    """Một tập hàng (peptide, allele, nhãn) đã mã hoá. Các mảng cùng độ dài n."""
    __slots__ = ("pep", "al", "y", "P", "aid", "A", "S")

    def __init__(self, pep, al, y, P, aid, A, S=None):
        self.pep, self.al, self.y, self.P, self.aid, self.A, self.S = pep, al, y, P, aid, A, S    # S: chỉ số residue đầu peptide trong mảng ngữ cảnh protein (ctx)

    @property
    def n(self):
        return len(self.y)

    def sub(self, sel):
        """sel: mặt nạ bool hoặc chỉ số."""
        return Dataset(self.pep[sel], self.al[sel], self.y[sel], self.P[sel], self.aid[sel], self.A[sel],
                       None if self.S is None else self.S[sel])

    def with_peptide_codes(self, P):
        """Cùng allele, nhãn, pseudosequence nhưng peptide đổi theo mã P. Chuỗi `pep` cũng được dựng lại từ P:
        mô hình PLM nhận embedding theo CHUỖI, nên giữ chuỗi cũ sẽ bỏ qua đột biến."""
        lut = np.array(list(AAS) + ["X"])
        pep = np.array(["".join(r) for r in lut[np.clip(P, 0, 20)]])
        return Dataset(pep, self.al, self.y, P, self.aid, self.A)


class Data:
    def __init__(self, cfg, log=print):
        self.cfg, self.log = cfg, log
        self._load()
        if not getattr(self, "af811_protocol", False):
            self._restrict_to_pool()
        self._pseudosequences()
        self.hold = sorted(self.df[self.df.split == "allele_holdout"].allele.unique())
        log(f"allele holdout: {self.hold}")
        self._cache = {}

    # ------------------------------------------------------------------ nạp
    def _load(self):
        cfg, log = self.cfg, self.log
        path = os.path.join(cfg.ds_dir, "dataset.parquet")
        if not os.path.exists(path):
            raise SystemExit(f"Không thấy {path}. Chạy scripts/prepare_data.py --datasets {cfg.dataset} "
                             f"(data.ipynb), rồi copy_data.sh (train.ipynb, Setup).")
        import pyarrow.parquet as pq
        hdr = pq.ParquetFile(path).schema.names
        self.has_study = "pmids" in hdr and "parent" in hdr
        extra = [c for c in ("pmids", "parent", "protein", "protein_split", "late", "ext_known", "n_flank", "c_flank",
                             "pride_projects", "decoy_convention") if c in hdr]
        df = pd.read_parquet(path, columns=["peptide", "allele", "label", "neg_type", "split", "fold"] + extra)
        if getattr(self, "af811_protocol", False):
            self.source_row_count = len(df)
            df["source_row"] = np.arange(len(df))
        if cfg.ctx_dir:                                  # chỉ mục ngữ cảnh protein (scripts/build_ctx.py), cùng thứ tự hàng với parquet
            cs = np.load(os.path.join(cfg.ds_dir, cfg.ctx_dir, "ctx_start.npy"))
            assert len(cs) == len(df), f"ctx_start.npy có {len(cs):,} hàng, dataset.parquet có {len(df):,}: dựng lại bằng build_ctx.py"
            df["cstart"] = cs.astype(np.int64)
        if self.has_study and not getattr(self, "af811_protocol", False):
            # nghiên cứu nguồn của mỗi hàng: dương lấy từ pmids; decoy thừa hưởng từ peptide dương mà nó đối chiếu
            pos = df.neg_type == "pos"
            first = df.pmids.astype(str).str.split(";").str[0].where(pos & df.pmids.notna(), "")
            by_pep = dict(zip(zip(df.peptide[pos], df.allele[pos]), first[pos]))
            study = first.where(pos, pd.Series([by_pep.get(k, "") for k in zip(df.parent.astype(str), df.allele)],
                                               index=df.index))
            held = {x for x in study.unique() if x and zlib.crc32(x.encode()) % 5 == 0}
            df["sheld"] = study.isin(held).values
            log(f"giữ lại {len(held)} / {study[study != ''].nunique()} nghiên cứu cho H; "
                f"dương dev bị giữ lại: {int((df.sheld & (df.split == 'dev') & pos).sum()):,}")
            df = df.drop(columns=["pmids", "parent"])
        elif not getattr(self, "af811_protocol", False):
            df["sheld"] = False
            log("dataset không có pmids/parent: bỏ thí nghiệm H")
        df["neg_type"] = df["neg_type"].replace({"N4": "N3"})
        if cfg.var_input and "n_flank" not in df:
            log("CẢNH BÁO: dataset không có cột n_flank / c_flank: mọi flank sẽ là đệm (mô hình có ~flank=1 không thấy gì)")
        n_all = len(df)
        if cfg.ctx_dir:                                  # mọi mô hình của lần chạy này dùng CÙNG tập hàng: bỏ hàng không có vị trí (N3)
            df = df[df.cstart >= 0]
            log(f"ctx: giữ {len(df):,}/{n_all:,} hàng có vị trí trong protein (N3 xáo trộn và hàng không khớp bị bỏ)")
            n_all = len(df)
        df = df[df.peptide.str.len().isin(cfg.lengths)].reset_index(drop=True)
        if len(df) != n_all:
            log(f"lọc theo độ dài {cfg.lengths}: {len(df):,}/{n_all:,} hàng")
        assert len(df), f"dataset không có peptide độ dài {cfg.lengths}"
        # dấu vân tay dataset, tính TRƯỚC khi giới hạn pool, để Runner phát hiện dataset đã đổi
        self.dataset_id = f"{len(df)}|{df.allele.nunique()}|{int(df.label.sum())}"
        log(f"dataset: {len(df):,} hàng, {df.allele.nunique()} allele")
        log(df.groupby(["split", "neg_type"]).size().unstack(fill_value=0).to_string())
        self.df = df

    def _restrict_to_pool(self):
        """Pool peptide CỐ ĐỊNH (seed 0). Toàn bộ thí nghiệm bị giới hạn trong pool, kể cả mô hình không dùng PLM,
        để mọi so sánh đều trên cùng số hàng và embedding chỉ phải tính một lần cho mỗi PLM."""
        cfg, df, log = self.cfg, self.df, self.log
        tneg = cfg.train_neg
        if cfg.cache_rows:
            r = np.random.default_rng(0)
            negs = cfg.cache_negs or [tneg]
            keep = df[df.split.isin(cfg.cache_splits) & ((df.neg_type == "pos") | (df.neg_type == tneg))]
            dev = df[(df.split == "dev") & ((df.neg_type == "pos") | (df.neg_type == tneg))]
            peps = set(keep.peptide)
            for fold, n in [(1, cfg.cache_rows), (0, max(1, cfg.cache_rows // 3))]:
                f = dev[dev.fold == fold]
                peps |= set(f.peptide.values[r.choice(len(f), min(n, len(f)), replace=False)])
            # decoy khác train_neg chỉ CỘNG THÊM, không đổi phần của train_neg (cache cũ vẫn dùng lại được)
            for ng in [x for x in negs if x != tneg]:
                peps |= set(df.loc[df.split.isin(cfg.cache_splits) & (df.neg_type == ng), "peptide"])
                d2 = df[(df.split == "dev") & (df.neg_type == ng)]
                for fold, n in [(1, cfg.cache_rows), (0, max(1, cfg.cache_rows // 3))]:
                    f2 = d2[d2.fold == fold]
                    peps |= set(f2.peptide.values[r.choice(len(f2), min(n, len(f2)), replace=False)])
            n0 = len(df)
            df = df[df.peptide.isin(peps)].reset_index(drop=True)
            log(f"\npool cache (seed 0, decoy {'+'.join(negs)}): {len(peps):,} peptide -> {len(df):,}/{n0:,} hàng")
            log(df.groupby(["split", "neg_type"]).size().unstack(fill_value=0).to_string())
        self.df = df
        self.peptides = sorted(set(df.peptide))

    def _pseudosequences(self):
        cfg, log = self.cfg, self.log
        if set(self.df.allele.unique()) == {"ANY"}:                     # dataset v3 allele-free: không có allele, pseudosequence giả
            self.alleles, self.pseudo, self.aidx = ["ANY"], {"ANY": "A" * 34}, {"ANY": 0}
            self.ps_arr = encode(["A" * 34], 34)
            log("dataset allele-free: bỏ pseudosequence (chỉ dùng chế độ !free; E, L, allele_holdout không có nghĩa)")
            return
        fa = os.path.join(cfg.ds_dir, "hla_prot.fasta")
        if set(self.df.allele.unique()) != {"ANY"} and not os.path.exists(fa):
            raise SystemExit(f"Không thấy {fa}. Đặt hla_prot.fasta (IPD-IMGT/HLA) vào data/raw/{cfg.dataset}/ rồi chạy "
                             f"lại prepare_data.py; script sẽ copy sang data/processed/{cfg.dataset}/.")
        seqs, name = {}, None
        for line in open(fa):
            if line.startswith(">"):
                name = line.split()[1]
                seqs[name] = []
            else:
                seqs[name].append(line.strip())
        seqs = {k: "".join(v) for k, v in seqs.items()}

        def pseudo(al):
            a = al.replace("HLA-", "")
            k = [n for n in seqs if n.startswith(a + ":") or n == a]
            if not k:
                return None
            s = seqs[k[0]]
            m = re.search(r"[GC]S[HR]S[MR]RY", s)
            return None if m is None else "".join(s[m.start() + p - 1] for p in POS34)

        alleles = sorted(self.df.allele.unique())
        ps = {a: pseudo(a) for a in alleles}
        bad = [a for a, p in ps.items() if p is None]
        if bad:
            log("không tạo được pseudosequence cho:", bad)
            self.df = self.df[~self.df.allele.isin(bad)].reset_index(drop=True)
            alleles = [a for a in alleles if a not in bad]
        if ps.get("HLA-A*02:01") and ps["HLA-A*02:01"] != A02_PSEUDO:
            log("CẢNH BÁO: pseudosequence A*02:01 khác giá trị NetMHCpan đã biết:", ps["HLA-A*02:01"])
        self.alleles = alleles
        self.pseudo = ps
        self.aidx = {a: i for i, a in enumerate(alleles)}
        self.ps_arr = encode([ps[a] for a in alleles], 34)

    # ------------------------------------------------------------------ truy vấn
    def ctx_array(self):
        """Mảng embedding residue (R, dim) float16 của mọi protein trong ctx (np.memmap)."""
        return np.load(os.path.join(self.cfg.ds_dir, self.cfg.ctx_dir, "ctx_emb.npy"), mmap_mode="r")

    def _dataset(self, d):
        d = d.reset_index(drop=True)
        aid = np.array([self.aidx[a] for a in d.allele.values], dtype=np.int64)
        if self.cfg.var_input:                       # mạng độ dài biến thiên: P là bố cục 22 cột của encode_var
            P = encode_var(d.peptide.values, d.n_flank.values if "n_flank" in d else None,
                           d.c_flank.values if "c_flank" in d else None)
        else:
            P = encode(list(d.peptide.values), L)
        S = d.cstart.values.astype(np.int64) if self.cfg.ctx_dir else None
        return Dataset(d.peptide.values, d.allele.values, d.label.values.astype(np.int8), P, aid, self.ps_arr[aid], S)

    def get(self, splits, neg, *, fold_in=None, fold_not=None, cap=None, held=None, seed=0, late=None):
        d = self.df[self.df.split.isin(splits) & ((self.df.neg_type == "pos") | (self.df.neg_type == neg))]
        if held is not None:
            d = d[d.sheld == held]
        if late is not None:
            d = d[d.late.astype(bool) == late]
        if fold_in is not None:
            d = d[d.fold.isin(fold_in)]
        if fold_not is not None:
            d = d[~d.fold.isin(fold_not)]
        if cap and len(d) > cap:
            d = d.sample(cap, random_state=seed)
        return self._dataset(d)

    def train_ratio(self, ratio, types, seed):
        """Huấn luyện với `ratio` âm cho mỗi dương: MỌI dương train (dev, fold 1) cộng `ratio` x số dương âm lấy ngẫu nhiên (cố định theo seed)
        từ các decoy loại `types` (trộn đều nếu nhiều loại). Không giới hạn max_train_rows. Cần dataset có đủ âm mỗi dương
        (v3: NEG_RATIO_TRAIN x số loại >= ratio) và cache_rows=null (pool cache chỉ giữ một loại decoy)."""
        key = ("tr", ratio, tuple(types), seed)
        if key not in self._cache:
            df = self.df[(self.df.split == "dev") & (self.df.fold == 1)]
            pos = df[df.neg_type == "pos"]
            pool = df[df.neg_type.isin(types)]
            n = int(round(ratio * len(pos)))
            if len(pool) < n and len(pool) >= 0.8 * n:        # thiếu <= 20% (vd N2 ở protein dày ligand): lấy hết, ghi log
                self.log(f"   CẢNH BÁO: train 1:{ratio} ({'+'.join(types)}) cần {n:,} âm, chỉ có {len(pool):,}: dùng hết "
                         f"(tỉ lệ thực {len(pool) / len(pos):.2f})")
                n = len(pool)
            if len(pool) < n:
                raise ValueError(f"tỉ lệ 1:{ratio} cần {n:,} âm nhưng train chỉ có {len(pool):,} âm loại {list(types)}: dựng lại với "
                                 f"NEG_RATIO_TRAIN lớn hơn, và đặt cache_rows=null (pool cache chỉ giữ một loại decoy)")
            neg = pool.sample(n, random_state=seed)
            self.log(f"   train 1:{ratio} ({'+'.join(types)}): {len(pos):,} dương + {len(neg):,} âm")
            self._cache[key] = self._dataset(pd.concat([pos, neg]).sample(frac=1, random_state=seed))
        return self._cache[key]

    def train_val(self, neg, seed, held=None):
        """Train = dev trừ fold 0; val = fold 0. Có thể giới hạn theo nghiên cứu (held=False cho H)."""
        key = ("tv", neg, seed, held)
        if key not in self._cache:
            self._cache[key] = (
                self.get(["dev"], neg, fold_not=[0], cap=self.cfg.max_train_rows, held=held, seed=seed),
                self.get(["dev"], neg, fold_in=[0], cap=100_000, held=held, seed=seed))
        return self._cache[key]

    def test_df(self, split, neg):
        """DataFrame của tập test (cùng thứ tự hàng với test_set), giữ đủ cột như n_flank, c_flank."""
        if split == "study_holdout":
            seen = set(self.df.peptide[(self.df.split == "dev") & ~self.df.sheld & (self.df.label == 1)])
            d = self.df[(self.df.split == "dev") & self.df.sheld & ((self.df.neg_type == "pos") | (self.df.neg_type == neg))]
            d = d[~d.peptide.isin(seen)]
        elif split in ("test_pre", "test_post"):                  # dataset v3: phần cũ / mới (cột late) của tập test
            d = self.df[(self.df.split == "test") & ((self.df.neg_type == "pos") | (self.df.neg_type == neg))]
            d = d[d.late.astype(bool) == (split == "test_post")]
        elif split in ("ext_novel", "ext_known"):                 # dataset v3: ngoài IEDB hoàn toàn mới / đã có trong IEDB (cột ext_known)
            d = self.df[(self.df.split == "ext_test") & ((self.df.neg_type == "pos") | (self.df.neg_type == neg))]
            d = d[d.ext_known.astype(bool) == (split == "ext_known")]
        else:
            d = self.df[(self.df.split == split) & ((self.df.neg_type == "pos") | (self.df.neg_type == neg))]
        return d.reset_index(drop=True)

    def test_set(self, split, neg):
        key = ("test", split, neg)
        if key not in self._cache:
            self._cache[key] = self._dataset(self.test_df(split, neg))
        return self._cache[key]
