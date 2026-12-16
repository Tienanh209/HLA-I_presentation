# -*- coding: utf-8 -*-
"""Bảng tóm tắt: trung bình ± độ lệch chuẩn qua các seed, và chênh reliant - free."""
from __future__ import annotations

import numpy as np
import pandas as pd

TITLES = [("A", "A: ablation 2x2, đầu vào x classifier"), ("B", "B: encoder peptide nào tốt nhất"),
          ("C", "C: classifier nào"), ("E", "E: mã hoá allele (free / id / reliant)"), ("F", "F: dữ liệu công bố sau T"),
          ("H", "H: rò rỉ theo nghiên cứu"), ("K", "K: so với công cụ đã công bố"), ("R", "R: tỉ lệ âm khi huấn luyện")]


def tune_table(S, R):
    """T: mỗi dòng một cấu hình siêu tham số của main, tách theo chế độ allele (reliant | free). Chọn theo AUPRC VALIDATION
    (cột val), không theo test. Chỉ đổi MỘT tham số mỗi lần quanh mặc định, nên không thấy tương tác giữa các tham số."""
    t = R[(R.exp == "T") & (R.test_set == f"{S.cfg.primary_split}|{S.cfg.train_neg}")].copy()
    if t.empty:
        return
    t["allele"] = t.model.map(lambda m: "free" if "!free" in m else "reliant" if "!reliant" in m else "id" if "!id" in m else "")
    t["config"] = t.model.str.extract(r"~([^@]+)")[0].fillna("default")
    t["param"] = t.config.str.split("=").str[0].replace("default", "(mặc định)")
    for c in ("val_auprc", "n_params", "train_sec"):
        if c not in t:
            t[c] = np.nan
    parts = []
    for amode, ta in t.groupby("allele", sort=False):
        g = ta.groupby(["param", "config"], sort=False)
        T = g.agg(seeds=("seed", "nunique"), val=("val_auprc", "mean"), val_sd=("val_auprc", "std"),
                  test=("auprc", "mean"), test_sd=("auprc", "std"), rec90=("rec90", "mean"),
                  n_params=("n_params", "mean"), sec=("train_sec", "mean")).reset_index()
        d = T[T.param == "(mặc định)"]
        if len(d):
            T["val_vs_default"] = T.val - float(d.val.iloc[0])
            T["test_vs_default"] = T.test - float(d.test.iloc[0])
        T["best_by_val"] = T.val == T.val.max()
        T.insert(0, "allele", amode)
        parts.append(T)
        S.log(f"\n--- T: siêu tham số của {S.cfg.main} ({amode}), từng tham số một quanh mặc định (chọn theo val, báo cáo test) ---")
        S.log(T.drop(columns="allele").round(4).to_string(index=False))
        b = T.loc[T.val.idxmax()]
        S.log(f"   tốt nhất theo validation ({amode}): {b.config} (val {b.val:.4f}, test {b.test:.4f}). Lưu ý: nếu chênh lệch "
              f"nhỏ hơn độ lệch giữa seed thì chưa nói được gì; đổi một tham số mỗi lần nên bỏ qua tương tác.")
    pd.concat(parts).round(4).to_csv(f"{S.cfg.tables_dir}/tune_{S.cfg.main}.csv", index=False)


def decoy_matrix(S, T):
    """D: AUPRC theo (decoy huấn luyện x decoy kiểm tra) của main."""
    d = T[T.exp == "D"]
    if d.empty:
        return
    P = d.pivot_table(index="train_neg", columns="test_neg", values="auprc", aggfunc="mean")
    P.round(4).to_csv(f"{S.cfg.tables_dir}/decoy_matrix_{S.cfg.run_name}.csv")
    S.log("\n--- D: AUPRC (hàng = decoy huấn luyện, cột = decoy kiểm tra) ---")
    S.log(P.round(3).to_string())


def summarize(S):
    cfg, log = S.cfg, S.log
    log(f"\n=== TÓM TẮT: trung bình ± độ lệch chuẩn qua {len(cfg.seeds)} seed ===")
    R = S.store.frame()
    if R.empty:
        return
    R = R[~R.test_set.str.contains(":")]
    g = R.groupby(["exp", "model", "train_neg", "test_set", "test_neg"], sort=False)
    mcc = ("mcc", "mean") if "mcc" in R else ("auroc", "mean")
    T = g.agg(seeds=("seed", "nunique"), auprc=("auprc", "mean"), auprc_sd=("auprc", "std"),
              auprc_ci_lo=("auprc_lo", "mean"), auprc_ci_hi=("auprc_hi", "mean"), chance=("chance_auprc", "mean"),
              rec90=("rec90", "mean"), rec90_sd=("rec90", "std"), auroc=("auroc", "mean"), mcc=mcc).reset_index()
    T.to_csv(f"{cfg.out_dir}/summary.csv", index=False)
    T.to_csv(f"{cfg.tables_dir}/summary_{cfg.run_name}.csv", index=False)
    pd.set_option("display.width", 230)
    log(T.round(3).to_string(index=False))

    # chênh reliant - free ở từng mô hình (câu hỏi của S2), trên conv_test
    G = T[T.test_set == f"{cfg.primary_split}|{cfg.train_neg}"].copy()
    G["amode"] = np.where(G.model.str.contains("!free", regex=False), "free",
                          np.where(G.model.str.contains("!reliant", regex=False), "reliant", ""))
    G = G[G.amode != ""]
    if len(G):
        G["base"] = G.model.str.replace("@S", "", regex=False).str.replace("!free", "", regex=False) \
                           .str.replace("!reliant", "", regex=False)
        P = G.pivot_table(index=["exp", "base"], columns="amode", values="auprc", aggfunc="mean")
        for c in ("free", "reliant"):
            if c not in P:
                P[c] = np.nan
        P["reliant_minus_free"] = P["reliant"] - P["free"]
        P = P[["free", "reliant", "reliant_minus_free"]]
        P.to_csv(f"{cfg.out_dir}/gap_reliant_vs_free.csv")
        P.to_csv(f"{cfg.tables_dir}/gap_{cfg.run_name}.csv")
        log("\n--- Chênh AUPRC allele-reliant so với allele-free (conv_test) ---")
        log(P.round(3).to_string())
    decoy_matrix(S, T)
    tune_table(S, R)
    for e, title in TITLES:
        s = T[T.exp == e]
        if len(s):
            log(f"\n--- {title} ---")
            log(s[["model", "test_set", "auprc", "auprc_sd", "auprc_ci_lo", "auprc_ci_hi", "rec90", "auroc", "seeds"]]
                .sort_values("auprc", ascending=False).round(3).to_string(index=False))
