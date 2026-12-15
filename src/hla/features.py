# -*- coding: utf-8 -*-
"""Biểu diễn peptide cho MLP và hồi quy logistic (vector phẳng)."""
from __future__ import annotations

import numpy as np

from .data import AAS, L

_BLOSUM = None


def onehot(codes):
    """(n, k) mã 0..20 -> (n, 20k) one-hot (mã 20 = lạ = toàn 0)."""
    return np.eye(21, dtype=np.float16)[codes][..., :20].reshape(len(codes), -1)


def blosum():
    global _BLOSUM
    if _BLOSUM is None:
        try:
            from Bio.Align import substitution_matrices
        except ImportError:                       # biopython chưa có
            import subprocess, sys
            subprocess.run([sys.executable, "-m", "pip", "install", "-q", "biopython"], check=True)
            from Bio.Align import substitution_matrices
        b = substitution_matrices.load("BLOSUM62")
        _BLOSUM = np.array([[b[a][c] for c in AAS] for a in AAS], dtype=np.float16) / 4
    return _BLOSUM


# Các biểu diễn peptide. "esm*" cần PLM; kind "esmmean" mất vị trí, "esmpos" giữ từng vị trí,
# "ohesmpos" = one-hot NỐI esmpos (PLM có thêm được gì LÊN TRÊN one-hot không?)
PEPTIDE_FEATURES = ("onehot", "aac", "blosum", "aacdpc", "esmmean", "esmpos", "ohesmpos")
NEEDS_PLM = ("esmmean", "esmpos", "ohesmpos")


def peptide_vector(kind, d, embed=None, tag=None):
    P = d.P
    if kind == "onehot":
        return onehot(P)
    if kind == "aac":                             # chỉ thành phần acid amin: mất hoàn toàn vị trí
        return np.eye(20, dtype=np.float32)[np.clip(P, 0, 19)].mean(1).astype(np.float16)
    if kind == "blosum":
        return blosum()[np.clip(P, 0, 19)].reshape(d.n, -1)
    if kind == "aacdpc":
        oh = np.eye(20, dtype=np.float32)[np.clip(P, 0, 19)]
        dpc = np.einsum("nia,nib->nab", oh[:, :-1], oh[:, 1:]).reshape(d.n, -1) / (L - 1)
        return np.hstack([oh.mean(1), dpc]).astype(np.float16)
    if kind in NEEDS_PLM:
        E = embed(d.pep, tag)
        if kind == "esmmean":
            return E.astype(np.float32).mean(1).astype(np.float16)
        if kind == "esmpos":
            return E.reshape(d.n, -1)
        return np.hstack([onehot(P), E.reshape(d.n, -1)])
    raise ValueError(f"biểu diễn lạ: {kind}")


# Đầu vào THEO VỊ TRÍ (n, 9, 20) cho mạng khi không dùng PLM: tag đứng sau '#' trong tên mô hình, ví dụ gatv2!reliant#aac
#   blosum  hàng BLOSUM62 của acid amin tại mỗi vị trí
#   aac     thành phần acid amin của cả peptide, lặp lại ở mọi vị trí (mất thứ tự; nút chỉ khác nhau nhờ embedding vị trí)
FEAT_TAGS = ("aac", "blosum")


def position_features(tag, d):
    P = np.clip(d.P, 0, 19)
    if tag == "blosum":
        return blosum()[P]
    if tag == "aac":
        comp = np.eye(20, dtype=np.float32)[P].mean(1)
        return np.repeat(comp[:, None, :], L, axis=1).astype(np.float16)
    raise ValueError(f"đầu vào theo vị trí lạ: {tag}")


def feature_matrix(kind, d, use_allele, embed=None, tag=None):
    """Biểu diễn peptide, nối one-hot của pseudosequence 34 residue nếu use_allele."""
    pep = peptide_vector(kind, d, embed, tag)
    parts = [pep, onehot(d.A)] if use_allele else [pep]
    return np.hstack(parts).astype(np.float16)
