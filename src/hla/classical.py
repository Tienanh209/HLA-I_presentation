"""Feature extraction and estimators for fixed-size AF811 classifiers."""
from __future__ import annotations

import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression, SGDClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from .data import LMAX, NFL, PAD


def onehot_features(d, use_flank: bool = True) -> np.ndarray:
    """Flattened one-hot for (core 11 [+ flank N 5 + flank C 5]) + normalized length."""
    P = d.P
    n_pos = LMAX + 2 * NFL if use_flank else LMAX
    codes = np.clip(P[:, :n_pos], 0, PAD)
    oh = np.eye(PAD + 1, dtype=np.float32)[codes].reshape(len(P), -1)
    ln = (P[:, -1:].astype(np.float32) - 9.5) / 1.5
    return np.concatenate([oh, ln], axis=1)


def ctx_pool_features(d, ctx_arr: np.ndarray, use_flank: bool = True, pool: str = "flatten", batch: int = 16384) -> np.ndarray:
    """Extract fixed-size features from whole-protein PLM embeddings (#ctx).
    pool='flatten': padded core (11 * dim) [+ mean N-flank + mean C-flank] + length (preserves anchor positions!).
    pool='mean':    mean(core) [+ mean N-flank + mean C-flank] + length.
    """
    dim = ctx_arr.shape[1]
    n = d.n
    core_dim = (LMAX * dim) if pool == "flatten" else dim
    out_dim = core_dim + (2 * dim if use_flank else 0) + 1
    out = np.empty((n, out_dim), dtype=np.float32)
    ar = np.arange(LMAX)[None, :]
    s5 = np.arange(NFL)[None, :]
    rmax = ctx_arr.shape[0] - 1

    for i in range(0, n, batch):
        j = min(i + batch, n)
        P = d.P[i:j]
        S = d.S[i:j][:, None]
        ln = np.clip(P[:, -1], 1, LMAX)[:, None]

        # Core features
        cmask = (ar < ln)
        cidx = np.clip(np.where(cmask, S + ar, 0), 0, rmax)
        cemb = ctx_arr[cidx].astype(np.float32) * cmask[:, :, None]
        if pool == "flatten":
            core_feat = cemb.reshape(j - i, LMAX * dim)
        else:
            core_feat = cemb.sum(1) / np.maximum(cmask.sum(1, keepdims=True), 1)
        parts = [core_feat]

        if use_flank:
            # N-flank mean
            nmask = (P[:, LMAX:LMAX + NFL] != PAD)
            nidx = np.clip(np.where(nmask, S - NFL + s5, 0), 0, rmax)
            nemb = ctx_arr[nidx].astype(np.float32)
            nmean = (nemb * nmask[:, :, None]).sum(1) / np.maximum(nmask.sum(1, keepdims=True), 1)
            # C-flank mean
            cm2 = (P[:, LMAX + NFL:LMAX + 2 * NFL] != PAD)
            cidx2 = np.clip(np.where(cm2, S + ln + s5, 0), 0, rmax)
            cemb2 = ctx_arr[cidx2].astype(np.float32)
            cmean2 = (cemb2 * cm2[:, :, None]).sum(1) / np.maximum(cm2.sum(1, keepdims=True), 1)
            parts.extend([nmean, cmean2])

        parts.append((ln.astype(np.float32) - 9.5) / 1.5)
        out[i:j] = np.concatenate(parts, axis=1)
    return out


def make_model(name: str, seed: int):
    if name in ("onehot_lr", "plm_lr"):
        return make_pipeline(StandardScaler(), LogisticRegression(max_iter=500, C=1.0, solver="lbfgs"))
    if name == "plm_svm":
        return make_pipeline(StandardScaler(), SGDClassifier(loss="hinge", alpha=1e-4, max_iter=1000, random_state=seed))
    if name == "plm_rf":
        return RandomForestClassifier(n_estimators=200, max_depth=16, n_jobs=-1, random_state=seed)
    if name == "plm_lightgbm":
        from lightgbm import LGBMClassifier
        return LGBMClassifier(n_estimators=200, random_state=seed, verbosity=-1)
    raise ValueError(f"Unknown model: {name}")


def score_model(clf, X, **kwargs):
    if hasattr(clf, "decision_function"):
        return clf.decision_function(X)
    return clf.predict_proba(X, **kwargs)[:, 1]


def score_dataset(clf, d, feat_fn, chunk: int = 50_000, **kwargs) -> np.ndarray:
    """Score a Dataset in small row chunks so StandardScaler never copies a huge test matrix."""
    out = np.empty(d.n, dtype=np.float32)
    for i in range(0, d.n, chunk):
        j = min(i + chunk, d.n)
        idx = np.arange(i, j)
        Xc = feat_fn(d.sub(idx))
        out[i:j] = score_model(clf, Xc, **kwargs).astype(np.float32)
    return out
