"""Score interchange for published and externally retrained AF811 models."""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from . import baselines


class ScoreUnavailable(Exception):
    pass


def export_frame(path, frame):
    out = frame[["source_row", "peptide", "allele", "n_flank", "c_flank", "label", "protein"]].copy()
    out.insert(0, "row", np.arange(len(out)))
    out["allele_netmhcpan"] = out.allele.map(baselines.netmhcpan_allele)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        old = pd.read_csv(path, keep_default_na=False)
        if not np.array_equal(old.fillna("").to_numpy(), out.fillna("").to_numpy()):
            raise ValueError(f"{path} belongs to another cohort. Choose a new run name.")
    else:
        out.to_csv(path, index=False)
    return out


def score_vector(source, path, frame):
    path = Path(path)
    if not path.exists():
        raise ScoreUnavailable(str(path))
    expected = export_frame(source, frame)
    scores = pd.read_csv(path)
    if (not {"row", "score"}.issubset(scores)
            or not np.array_equal(scores.row, expected.row)
            or ("source_row" in scores and not np.array_equal(scores.source_row, expected.source_row))):
        raise ValueError(f"Misaligned score rows in {path}")
    values = scores.score.to_numpy(float)
    if not np.isfinite(values).all():
        raise ValueError(f"{path} has {int((~np.isfinite(values)).sum()):,} missing or nonfinite scores")
    return pd.Series(values, index=expected.source_row)


def export_zero(cfg, data):
    for neg in cfg.k_negs:
        for split in cfg.k_splits:
            frame = external_frame(data, split, neg)
            export_frame(baselines.test_path(cfg, split, neg), frame)


def external_frame(data, split, neg):
    return data.evaluation("val", neg) if split == "val" else data.archive(split.removesuffix("_pool"), neg)


def zero_scores(cfg, data, fit):
    neg = fit.train_decoy
    tools = fit.model
    scores = [
        score_vector(baselines.test_path(cfg, split, neg), baselines.score_path(cfg, tools, split, neg),
                     external_frame(data, split, neg))
        for split in cfg.k_splits
    ]
    return scores[0].to_numpy(), pd.concat(scores[1:], verify_integrity=True)


def retrain_inputs(directory, data, neg, seed):
    directory = Path(directory)
    frames = {"train": data.training(neg, seed), "val": data.evaluation("val", neg)}
    frames.update({split: data.archive(split, neg) for split in ("test", "ext_test")})
    for split, frame in frames.items():
        export_frame(directory / f"{split}.csv", frame)
    return frames


def retrained_scores(directory, data, fit, seed, epochs):
    inputs = Path(directory) / "retrain" / f"seed_{seed}" / fit.train_decoy
    outputs = inputs / fit.model
    frames = retrain_inputs(inputs, data, fit.train_decoy, seed)
    val = frames["val"]
    candidates = []
    for epoch in range(1, epochs + 1):
        path = outputs / f"val_epoch_{epoch}.csv"
        values = score_vector(inputs / "val.csv", path, val)
        candidates.append((average_precision_score(val.label, values), values.to_numpy()))
    best = max(range(epochs), key=lambda index: candidates[index][0])
    val_ap, val_scores = candidates[best]
    scores = [
        score_vector(inputs / f"{split}.csv", outputs / f"{split}_epoch_{best + 1}.csv", frames[split])
        for split in ("test", "ext_test")
    ]
    return val_scores, pd.concat(scores, verify_integrity=True), best + 1, val_ap, len(frames["train"]), [ap for ap, _ in candidates]
