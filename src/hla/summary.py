# -*- coding: utf-8 -*-
"""Bảng tóm tắt: trung bình ± độ lệch chuẩn qua các seed, và chênh reliant - free."""
from __future__ import annotations

import numpy as np
import pandas as pd

TITLES = [("A", "A: ablation, baseline đi lên từ đâu"), ("B", "B: biểu diễn peptide nào tốt nhất"),
          ("C", "C: classifier nào")]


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
    G = T[T.test_set == f"conv_test|{cfg.train_neg}"].copy()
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
    for e, title in TITLES:
        s = T[T.exp == e]
        if len(s):
            log(f"\n--- {title} ---")
            log(s[["model", "auprc", "auprc_sd", "auprc_ci_lo", "auprc_ci_hi", "rec90", "auroc", "seeds"]]
                .sort_values("auprc", ascending=False).round(3).to_string(index=False))
