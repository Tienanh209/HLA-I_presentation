"""Tiện ích dùng chung: đường dẫn project, log, seed, checkpoint, git hash, khóa API, metric."""
import csv
import logging
import os
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parent.parent  # thư mục project


def project_path(p) -> Path:
    """Đường dẫn tương đối được hiểu là tính từ thư mục project (chạy ở Mac hay Colab đều đúng)."""
    p = Path(p)
    return p if p.is_absolute() else ROOT / p


def describe_device(device, log):
    if device.type == "cuda":
        props = torch.cuda.get_device_properties(0)
        log.info(f"GPU: {props.name} | {props.total_memory / 1024**3:.1f} GB | CUDA {torch.version.cuda}")
    else:
        log.info("GPU: không có, chạy trên CPU")


def set_seed(seed: int):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)


def save_checkpoint(path: Path, state: dict):
    tmp = path.with_suffix(".tmp")
    torch.save(state, tmp)
    os.replace(tmp, path)  # ghi nguyên tử, tránh file hỏng nếu bị ngắt giữa chừng


class _FlushFileHandler(logging.FileHandler):
    def emit(self, record):
        super().emit(record)
        self.flush()


def setup_logger(log_file: Path, name: str = "train") -> logging.Logger:
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s | %(message)s", "%Y-%m-%d %H:%M:%S")
    for h in (_FlushFileHandler(log_file, mode="a"), logging.StreamHandler(sys.stdout)):
        h.setFormatter(fmt)
        logger.addHandler(h)
    return logger


def git_commit_hash() -> str:
    """Commit đang chạy, có hậu tố -dirty nếu cây làm việc chưa sạch."""
    try:
        h = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, stderr=subprocess.DEVNULL).decode().strip()
        dirty = subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, stderr=subprocess.DEVNULL).decode().strip()
        return h + ("-dirty" if dirty else "")
    except Exception:
        return "unknown"


def load_secret(name: str):
    """Đọc khóa API: biến môi trường, file .secrets/<name>, hoặc dòng NAME=... trong .secrets/.env.
    Không in giá trị ra log."""
    if os.environ.get(name):
        return os.environ[name]
    sdir = ROOT / ".secrets"
    f = sdir / name
    if f.is_file():
        return f.read_text().strip()
    env = sdir / ".env"
    if env.is_file():
        for line in env.read_text().splitlines():
            if "=" in line and not line.lstrip().startswith("#"):
                k, v = line.split("=", 1)
                if k.strip() == name:
                    return v.strip().strip('"').strip("'")
    return None


class MetricsWriter:
    """Ghi thêm dòng vào metrics.csv (giữ dòng cũ khi resume)."""

    DEFAULT_FIELDS = ["step", "epoch", "split", "loss", "auroc", "aupr", "f1", "precision", "recall", "lr"]

    def __init__(self, path: Path, fields=None):
        self.path = Path(path)
        self.fields = list(fields) if fields else list(self.DEFAULT_FIELDS)
        if not self.path.exists():
            with open(self.path, "w", newline="") as f:
                csv.DictWriter(f, self.fields).writeheader()

    def write(self, **row):
        with open(self.path, "a", newline="") as f:
            csv.DictWriter(f, self.fields).writerow({k: row.get(k, "") for k in self.fields})


# ---- metric cho bài toán nhị phân (peptide có được trình diện hay không) ----

def average_precision(y: np.ndarray, s: np.ndarray) -> float:
    """AUPR (average precision, như sklearn)."""
    if y.sum() == 0:
        return float("nan")
    order = np.argsort(-s, kind="mergesort")
    y = y[order]
    tp = np.cumsum(y)
    prec = tp / np.arange(1, len(y) + 1)
    return float((prec * y).sum() / y.sum())


def auroc(y: np.ndarray, s: np.ndarray) -> float:
    """AUC-ROC bằng thứ hạng (xử lý điểm bằng nhau bằng thứ hạng trung bình)."""
    if y.sum() == 0 or y.sum() == len(y):
        return float("nan")
    order = np.argsort(s, kind="mergesort")
    s_sorted = s[order]
    ranks = np.empty(len(s), dtype=np.float64)
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s_sorted[j + 1] == s_sorted[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2 + 1  # thứ hạng từ 1
        i = j + 1
    n_pos, n_neg = y.sum(), len(y) - y.sum()
    return float((ranks[y == 1].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def binary_metrics(y_true: np.ndarray, scores: np.ndarray, threshold: float = 0.5) -> dict:
    """AUROC, AUPR, F1/precision/recall tại ngưỡng. scores = sigmoid(logits)."""
    y_true = np.asarray(y_true).ravel().astype(np.float64)
    scores = np.asarray(scores).ravel().astype(np.float64)
    y_pred = (scores > threshold).astype(np.float64)
    tp = float((y_true * y_pred).sum())
    fp = float(((1 - y_true) * y_pred).sum())
    fn = float((y_true * (1 - y_pred)).sum())
    prec = tp / max(tp + fp, 1e-9)
    rec = tp / max(tp + fn, 1e-9)
    return {"auroc": auroc(y_true, scores), "aupr": average_precision(y_true, scores),
            "f1": 2 * prec * rec / max(prec + rec, 1e-9), "precision": prec, "recall": rec}
