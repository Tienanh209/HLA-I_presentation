"""Vẽ loss / metric từ results/<run>/metrics.csv -> figures/<run>_{loss,metric}.{png,pdf}

  python scripts/plot.py --run baseline_v1 [--run baseline_v2 ...]
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.utils import project_path  # noqa: E402


def save(fig, stem: Path):
    fig.tight_layout()
    fig.savefig(stem.with_suffix(".png"), dpi=150)
    fig.savefig(stem.with_suffix(".pdf"))
    plt.close(fig)
    print(f"saved {stem}.png / .pdf")


def plot_run(run: str):
    path = project_path(f"results/{run}/metrics.csv")
    if not path.exists():
        print(f"[plot] chưa có {path} (run chưa ghi metric nào, xem train.log / nohup.out)")
        return
    df = pd.read_csv(path)
    if "split" not in df.columns:      # metrics.csv của thí nghiệm Stage 1 (exp/model/test_set/auprc...), không phải đường cong huấn luyện
        print(f"[plot] {path} là bảng kết quả thí nghiệm (không có cột split): xem results/{run}/summary.csv; "
              f"hình theo thí nghiệm sẽ thêm khi chốt kết quả.")
        return
    out = project_path("figures")
    out.mkdir(exist_ok=True)
    tr, va, te = (df[df["split"] == s] for s in ("train", "valid", "test"))

    fig, ax = plt.subplots(figsize=(6, 4))
    if len(tr):
        ax.plot(tr["step"], tr["loss"], label="train", lw=1)
    if len(va):
        ax.plot(va["step"], va["loss"], "o-", label="valid")
    ax.set(xlabel="step", ylabel="loss", title=f"{run}: loss")
    ax.grid(alpha=0.3)
    ax.legend()
    save(fig, out / f"{run}_loss")

    keys = [k for k in ("auroc", "aupr", "f1") if k in df.columns and len(va) and va[k].notna().any()]
    if keys:
        fig, ax = plt.subplots(figsize=(6, 4))
        for k in keys:
            ax.plot(va["step"], va[k], "o-", label=f"valid {k}")
        for _, r in te.iterrows():
            if pd.notna(r.get(keys[0])):
                ax.axhline(r[keys[0]], color="gray", ls=":", label=f"test {keys[0]} = {r[keys[0]]:.4f}")
        ax.set(xlabel="step", ylabel="metric", title=f"{run}: metric")
        ax.grid(alpha=0.3)
        ax.legend()
        save(fig, out / f"{run}_metric")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--run", action="append", required=True)
    for r in p.parse_args().run:
        plot_run(r)
