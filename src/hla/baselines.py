# -*- coding: utf-8 -*-
"""K: so với công cụ đã công bố (MHCflurry 2.0, NetMHCpan, MixMHCpred...) trên CHÍNH các hàng của tập test.

Luồng:
  1. export_tests: ghi mỗi tập test ra `results/<run>/baselines/test_<split>__<neg>.csv` (cột `row` = thứ tự hàng của
     Data.test_set, nên điểm công cụ ngoài ghép lại đúng hàng).
  2. Chấm điểm bằng công cụ ngoài (mhcflurry_scores, hoặc tự chạy công cụ khác) -> `scores_<tool>__<split>__<neg>.csv`
     với hai cột `row`, `score` (điểm càng cao càng có khả năng trình diện; với %Rank thì đổi dấu trước khi ghi).
  3. import_scores (chạy trong thí nghiệm K): tính AUPRC, AUROC, rec@P0.9 với cùng bootstrap theo nhóm peptide như mô hình
     của ta, ghi vào metrics.csv với tên mô hình `ext:<tool>`.

Lưu ý về công bằng (phải nêu trong bài): công cụ ngoài có thể đã huấn luyện trên peptide hoặc protein nằm trong tập test của ta,
và không có ngưỡng chọn trên validation của ta nên chỉ có các chỉ số theo thứ hạng (AUPRC, AUROC, rec@P0.9).
Dòng nào công cụ không cho điểm (allele không hỗ trợ) bị bỏ KHI TÍNH cho công cụ đó; số hàng dùng ghi ở cột n_pos, n_neg.
"""
from __future__ import annotations

import glob
import os
import re

import numpy as np
import pandas as pd

from .metrics import evaluate

SEP = "__"


def baseline_dir(cfg) -> str:
    return f"{cfg.out_dir}/baselines"


def netmhcpan_allele(a: str) -> str:
    """HLA-A*02:01 -> HLA-A02:01 (định dạng của NetMHCpan)."""
    return a.replace("*", "")


def test_path(cfg, split, neg) -> str:
    return f"{baseline_dir(cfg)}/test{SEP}{split}{SEP}{neg}.csv"


def export_tests(cfg, data, log=print, splits=None):
    """Ghi các tập test ra CSV cho công cụ ngoài. Chỉ ghi peptide, allele, nhãn: không ghi decoy ra ngoài nơi khác."""
    os.makedirs(baseline_dir(cfg), exist_ok=True)
    out = []
    for split in splits or cfg.k_splits:
        d = data.test_set(split, cfg.train_neg)
        if d.n == 0:
            log(f"   bỏ {split}: không có hàng")
            continue
        fn = test_path(cfg, split, cfg.train_neg)
        pd.DataFrame(dict(row=np.arange(d.n), peptide=d.pep, allele=d.al,
                          allele_netmhcpan=[netmhcpan_allele(a) for a in d.al], label=d.y)).to_csv(fn, index=False)
        log(f"   {fn}: {d.n:,} hàng, {int(d.y.sum()):,} dương, {len(set(d.al))} allele")
        out.append(fn)
    return out


def mhcflurry_scores(test_csv: str, out_csv: str, log=print):
    """Điểm presentation_score của MHCflurry 2.0 (Class1PresentationPredictor, KHÔNG có flank). Cần `pip install mhcflurry`
    và `mhcflurry-downloads fetch models_class1_presentation`. Allele không hỗ trợ cho điểm NaN."""
    from mhcflurry import Class1PresentationPredictor    # nạp muộn: chỉ cài trên Colab
    pred = Class1PresentationPredictor.load()
    df = pd.read_csv(test_csv)
    score = np.full(len(df), np.nan)
    for allele, g in df.groupby("allele", sort=False):
        try:
            r = pred.predict(peptides=g.peptide.tolist(), alleles=[allele], verbose=0, throw=False)
        except Exception as e:                                # noqa: BLE001
            log(f"   {allele}: bỏ ({type(e).__name__}: {str(e)[:100]})")
            continue
        if "peptide_num" in r:
            r = r.sort_values("peptide_num")
        score[g.index.values] = r["presentation_score"].to_numpy()
    n_nan = int(np.isnan(score).sum())
    log(f"   mhcflurry: {len(df) - n_nan:,}/{len(df):,} hàng có điểm")
    pd.DataFrame(dict(row=df.row, score=score)).to_csv(out_csv, index=False)


def find_score_files(cfg):
    """[(tool, split, neg, path)] của mọi file điểm trong thư mục baselines."""
    out = []
    for p in sorted(glob.glob(f"{baseline_dir(cfg)}/scores{SEP}*{SEP}*{SEP}*.csv")):
        m = re.fullmatch(rf"scores{SEP}(.+?){SEP}(.+?){SEP}(.+)\.csv", os.path.basename(p))
        if m:
            out.append((m.group(1), m.group(2), m.group(3), p))
    return out


def import_scores(S):
    """Ghi điểm các công cụ ngoài vào metrics.csv (exp K). Bỏ qua dòng đã có (khoá exp, model, test_set, seed)."""
    files = find_score_files(S.cfg)
    if not files:
        S.log(f"   chưa có file điểm công cụ ngoài ở {baseline_dir(S.cfg)} (scores__<tool>__<split>__<neg>.csv): "
              f"chỉ có dòng của mô hình ta. Xem scripts/baselines.py.")
        return
    for tool, split, neg, path in files:
        if split not in S.cfg.k_splits:
            continue
        d = S.data.test_set(split, neg)
        sc = pd.read_csv(path)
        if len(sc) != d.n or not np.array_equal(sc.row.values, np.arange(d.n)):
            raise ValueError(f"{path}: {len(sc)} hàng, cột row phải là 0..{d.n - 1} theo đúng thứ tự file test "
                             f"(đã export lại sau khi dataset đổi chưa?)")
        s_all = sc.score.to_numpy(float)
        name = f"ext:{tool}"
        todo = [(f"{split}|{neg}", None)]
        for a in sorted(set(d.al[d.y == 1])):
            if (d.y[d.al == a] == 1).sum() >= S.cfg.min_per_allele_test:
                todo.append((f"{split}:{a}|{neg}", a))
        rng = np.random.default_rng(0)
        for label, a in todo:
            if S.store.has("K", name, label, 0):
                continue
            mask = np.isfinite(s_all) & (np.ones(d.n, bool) if a is None else (d.al == a))
            dd = d.sub(mask)
            if len(set(dd.y)) < 2 or dd.y.sum() < 10:
                continue
            S.store.add(dict(exp="K", model=name, test_set=label, test_neg=neg, train_neg="", n_train=0, plm="", seed=0,
                             **evaluate(dd.y, s_all[mask], pd.factorize(dd.pep)[0], rng, S.cfg.n_boot)))
        r = S.store.find("K", name, f"{split}|{neg}", 0)
        if r:
            S.log(f"   K {name:<18} {split:<15} neg={neg}  AUPRC={r['auprc']:.3f} "
                  f"[{r['auprc_lo']:.3f}-{r['auprc_hi']:.3f}] (chance {r['chance_auprc']:.3f}, {r['n_pos']} dương)  "
                  f"rec@P0.9={r['rec90']:.3f}  AUROC={r['auroc']:.3f}")
