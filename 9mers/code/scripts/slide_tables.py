# -*- coding: utf-8 -*-
"""Bảng kết quả cho slide: Accuracy, Precision, Recall, AUC, AUPRC (trung bình ± sd qua seed) theo từng thí nghiệm.

  python scripts/slide_tables.py results/<run> [results/<run2> ...] [--out results/<run>/slides]

Đọc results/<run>/metrics.csv (nhiều run thì gộp lại; loao_rows.csv lấy ở run đầu). Ghi slide_metrics.csv (số) và slide_metrics.xlsx (mỗi thí nghiệm một sheet,
dạng "0.865 ± 0.004"; cần openpyxl, không có thì chỉ ghi CSV).

Cách tính (nhớ nói trên slide):
  - AUC = AUROC và AUPRC lấy trực tiếp từ điểm dự đoán, không phụ thuộc ngưỡng.
  - Precision, Recall, Accuracy tính tại MỘT ngưỡng cố định cho mỗi mô hình: ngưỡng điểm nhỏ nhất vẫn cho precision >= 0,9 trên
    VALIDATION (không chọn theo test). Vì vậy precision gần 0,9 theo thiết kế, và recall là cột đáng đọc.
  - Accuracy được suy ra từ precision, recall, n_pos, n_neg của chính hàng đó:
        TP = recall * n_pos;  FP = TP * (1 - precision) / precision;  TN = n_neg - FP;  accuracy = (TP + TN) / (n_pos + n_neg).
    Tập test có ~20 decoy mỗi dương (tỉ lệ 1:20), nên accuracy luôn cao (mô hình toàn "âm" đã đạt ~95%): đọc kèm cột chance.
  - --op f1: dùng ngưỡng làm F1 lớn nhất trên validation thay cho ngưỡng precision 0,9; luôn xác định, kể cả mô hình yếu.
  - Nếu trên validation không có ngưỡng nào đạt precision 0,9 (mô hình yếu), precision, recall, accuracy để trống ("n/a");
    "(k/3)" nghĩa là chỉ k trên 3 seed có ngưỡng. Cột train_neg là loại decoy dùng để huấn luyện (khác nhau ở D).
  - L (leave-one-allele-out) chỉ có AUC và AUPRC (không lưu ngưỡng).
"""
import argparse
import os

import numpy as np
import pandas as pd

METRICS = [("accuracy", "Accuracy"), ("precision", "Precision"), ("recall", "Recall"), ("mcc", "MCC"), ("auc", "AUC"),
           ("auprc", "AUPRC")]


def derive(df, op="p90"):
    """Thêm cột accuracy, precision, recall, mcc, auc, auprc cho từng hàng của metrics.csv.
    op = p90: ngưỡng precision >= 0,9 (thr_*, mcc); op = f1: ngưỡng F1 lớn nhất (f1_*), chỉ có ở run sau khi thêm cột này."""
    d = df.copy()
    d["auc"] = d["auroc"]
    if op == "f1":
        for k in ("precision", "recall", "accuracy", "mcc"):
            d[k] = d.get(f"f1_{k}", np.nan)
        return d
    d["precision"], d["recall"] = d.get("thr_precision", np.nan), d.get("thr_recall", np.nan)
    if "thr_accuracy" in d:
        d["accuracy"] = d["thr_accuracy"]
    else:                                              # run cũ: suy ra từ precision, recall, n_pos, n_neg
        tp = d.recall * d.n_pos
        ok = d.precision > 0
        fp = np.where(ok, tp * (1 - d.precision) / d.precision.where(ok, 1), np.nan)
        d["accuracy"] = (tp + (d.n_neg - fp)) / (d.n_pos + d.n_neg)
        d.loc[d.precision.isna() | d.recall.isna(), "accuracy"] = np.nan
    return d


def allele_mode(model):
    if "!reliant" in model:
        return "reliant"
    if "!free" in model:
        return "free"
    if "!id" in model or ":id" in model:
        return "id"
    return ""


def aggregate(d):
    d = d[~d.test_set.str.contains(":")]                      # bỏ các hàng theo từng allele
    d = d[d.model != "chance"]
    g = d.groupby(["exp", "model", "train_neg", "test_set"], sort=False)
    agg = {"seeds": ("seed", "nunique"), "thr_seeds": ("precision", "count"), "n_pos": ("n_pos", "mean"), "n_neg": ("n_neg", "mean"),
           "chance_auprc": ("chance_auprc", "mean")}
    for k, _ in METRICS:
        agg[k] = (k, "mean")
        agg[k + "_sd"] = (k, "std")
    T = g.agg(**agg).reset_index()
    T.insert(3, "allele", T.model.map(allele_mode))
    T["test_set"] = T.test_set.str.replace("|", " | ", regex=False)
    return T


def fmt(m, s, k=None, n=None):
    if pd.isna(m):
        return "n/a"
    out = f"{m:.3f}" if pd.isna(s) else f"{m:.3f} ± {s:.3f}"
    return out + (f" ({k}/{n})" if k is not None and k < n else "")


def pretty(T):
    P = T[["exp", "model", "train_neg", "allele", "test_set", "seeds"]].copy()
    for k, name in METRICS:
        thr = k in ("accuracy", "precision", "recall", "mcc")
        P[name] = [fmt(m, s, ts if thr else None, n) for m, s, ts, n in zip(T[k], T[k + "_sd"], T.thr_seeds, T.seeds)]
    P["chance"] = T.chance_auprc.round(3)
    return P


def loao_table(path):
    if not os.path.exists(path):
        return None
    r = pd.read_csv(path)
    g = r.groupby(["cls", "model"]).agg(alleles=("allele", "nunique"), seeds=("seed", "nunique"),
                                        unseen_auc=("unseen_auroc", "mean"), unseen_auprc=("unseen_auprc", "mean"),
                                        seen_auprc=("seen_auprc", "mean")).reset_index()
    return g.round(4)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run_dir", nargs="+")
    p.add_argument("--out")
    p.add_argument("--op", choices=["p90", "f1"], default="p90", help="điểm làm việc để tính precision/recall/accuracy/MCC")
    a = p.parse_args()
    out = a.out or os.path.join(a.run_dir[0], "slides")
    os.makedirs(out, exist_ok=True)
    d = derive(pd.concat([pd.read_csv(os.path.join(r, "metrics.csv")) for r in a.run_dir], ignore_index=True), a.op)
    T = aggregate(d)
    T.round(4).to_csv(os.path.join(out, "slide_metrics.csv"), index=False)
    P = pretty(T)
    L = loao_table(os.path.join(a.run_dir[0], "loao_rows.csv"))
    print(f"{len(T)} dòng -> {out}/slide_metrics.csv")
    try:
        with pd.ExcelWriter(os.path.join(out, "slide_metrics.xlsx")) as w:
            pd.DataFrame({"note": [l.strip() for l in __doc__.split("Cách tính (nhớ nói trên slide):")[1].split("\n") if l.strip()]}) \
                .to_excel(w, sheet_name="cach_tinh", index=False)
            T.round(4).to_excel(w, sheet_name="ALL_numeric", index=False)
            for e, g in P.groupby("exp", sort=True):
                g.drop(columns="exp").to_excel(w, sheet_name=f"exp_{e}", index=False)
            if L is not None:
                L.to_excel(w, sheet_name="exp_L_loao", index=False)
        print(f"-> {out}/slide_metrics.xlsx")
    except ImportError:
        print("thiếu openpyxl: chỉ ghi CSV (pip install openpyxl để có xlsx)")
    pd.set_option("display.width", 220)
    pd.set_option("display.max_rows", 300)
    for e, g in P.groupby("exp", sort=True):
        print(f"\n=== {e}")
        print(g.drop(columns="exp").to_string(index=False))
    if L is not None:
        print("\n=== L (leave-one-allele-out)")
        print(L.to_string(index=False))


if __name__ == "__main__":
    main()
