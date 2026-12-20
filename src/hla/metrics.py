# -*- coding: utf-8 -*-
"""Chỉ số: AUPRC, AUROC, recall tại precision 0,9; khoảng tin cậy bootstrap theo nhóm peptide."""
from __future__ import annotations

import numpy as np

_trapz = getattr(np, "trapezoid", None) or np.trapz


def curves(y, s, w):
    o = np.argsort(-s, kind="stable")
    s_, y_, w_ = s[o], y[o], w[o]
    tp = np.cumsum(w_ * y_)
    fp = np.cumsum(w_ * (1 - y_))
    last = np.r_[s_[1:] != s_[:-1], True]
    return tp[last], fp[last], s_[last]


def summarize(tp, fp):
    P, N = tp[-1], fp[-1]
    prec = tp / np.maximum(tp + fp, 1e-12)
    rec, fpr = tp / P, fp / N
    auprc = float(np.sum(np.diff(np.r_[0, rec]) * prec))
    auroc = float(_trapz(np.r_[0, rec], np.r_[0, fpr]))
    ok = prec >= 0.9
    return auroc, auprc, float(rec[ok].max()) if ok.any() else 0.0


def point_metrics(y, s):
    """(auroc, auprc, rec90) không bootstrap."""
    tp, fp, _ = curves(y.astype(float), s, np.ones(len(y)))
    return summarize(tp, fp)


def at_threshold(y, s, thr):
    """Precision, recall, accuracy, MCC khi dự đoán dương nếu điểm >= thr."""
    pr = s >= thr
    TP, FP = float((pr & (y == 1)).sum()), float((pr & (y == 0)).sum())
    FN, TN = float((~pr & (y == 1)).sum()), float((~pr & (y == 0)).sum())
    den = np.sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
    return dict(precision=TP / max(TP + FP, 1), recall=TP / max(TP + FN, 1), accuracy=(TP + TN) / len(y),
                mcc=(TP * TN - FP * FN) / den if den > 0 else 0.0)


def evaluate(y, s, groups, rng, n_boot=200, thr=None, thr_f1=None):
    """Chỉ số điểm + khoảng 95% bootstrap (lấy mẫu lại NHÓM peptide, không phải hàng)."""
    y = y.astype(float)
    if not len(y) or y.min() == y.max() or not np.isfinite(s).all():
        raise ValueError("Metrics require both classes and finite scores")
    order = np.argsort(-s, kind="stable")
    sorted_y, sorted_scores = y[order], s[order]
    _, groups = np.unique(groups[order], return_inverse=True)
    ends = np.flatnonzero(np.r_[sorted_scores[1:] != sorted_scores[:-1], True])

    def weighted(w):
        tp = np.cumsum(w * sorted_y)[ends]
        fp = np.cumsum(w * (1 - sorted_y))[ends]
        return summarize(tp, fp) if tp[-1] and fp[-1] else None

    au, ap, r90 = weighted(np.ones(len(y)))
    G = groups.max() + 1
    boots = []
    for _ in range(n_boot):
        w = np.bincount(rng.integers(0, G, G), minlength=G)[groups]
        sample = weighted(w)
        if sample is not None:
            boots.append(sample)
    lo, hi = np.percentile(boots, [2.5, 97.5], axis=0) if boots else np.full((2, 3), np.nan)
    out = dict(n_pos=int(y.sum()), n_neg=int(len(y) - y.sum()), chance_auprc=float(y.mean()),
               auroc=au, auroc_lo=lo[0], auroc_hi=hi[0], auprc=ap, auprc_lo=lo[1], auprc_hi=hi[1],
               rec90=r90, rec90_lo=lo[2], rec90_hi=hi[2])
    if thr is not None and np.isfinite(thr):                       # ngưỡng precision >= 0,9 chọn trên validation
        m = at_threshold(y, s, thr)
        out.update(thr_precision=m["precision"], thr_recall=m["recall"], thr_accuracy=m["accuracy"], mcc=m["mcc"])
    if thr_f1 is not None and np.isfinite(thr_f1):                 # ngưỡng F1 lớn nhất chọn trên validation (luôn xác định)
        m = at_threshold(y, s, thr_f1)
        out.update(f1_precision=m["precision"], f1_recall=m["recall"], f1_accuracy=m["accuracy"], f1_mcc=m["mcc"])
    return out


def threshold_f1(y, s):
    """Ngưỡng điểm làm F1 lớn nhất (chọn trên validation). Xác định cho mọi mô hình, kể cả mô hình quá yếu để đạt precision 0,9."""
    tp, fp, ss = curves(y.astype(float), s, np.ones(len(y)))
    prec = tp / np.maximum(tp + fp, 1e-12)
    rec = tp / max(tp[-1], 1e-12)
    f1 = 2 * prec * rec / np.maximum(prec + rec, 1e-12)
    return float(ss[int(np.argmax(f1))])


def threshold_p90(y, s):
    """Ngưỡng điểm nhỏ nhất vẫn cho precision >= 0,9 (chọn trên validation)."""
    tp, fp, ss = curves(y.astype(float), s, np.ones(len(y)))
    ok = tp / np.maximum(tp + fp, 1e-12) >= 0.9
    return float(ss[ok][-1]) if ok.any() else np.nan
