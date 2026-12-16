"""Tiền xử lý data HLA-I presentation: raw -> data/processed/<ds>/ + thống kê.

Đầu vào (data/raw/<ds>/), là đầu ra của pipeline thu thập (scripts/data_pipeline/, xem README ở đó):
  dataset.csv.gz            cột: peptide, allele, label, neg_type (pos|N1|N2|N3), split (dev|conv_test|temporal|allele_holdout|ext_test),
                            fold (1 train, 0 valid, -1 test), protein, protein_split, group_id, parent, pmids, n_studies,
                            first_date, tier_pos_min
  hla_prot.fasta            IPD-IMGT/HLA (pseudosequence NetMHCpan 34 vị trí)
  panel_allele_table.csv    (tuỳ chọn) lớp allele twin/intermediate/isolated cho thí nghiệm L
Đầu ra:
  data/processed/<ds>/dataset.parquet, hla_prot.fasta, panel_allele_table.csv, splits/default.json
  results/data_inventory/<ds>_stats.json   (để đọc thống kê mà không mở data/)

  python scripts/prepare_data.py --datasets hla9mer_s2 [--raw_dir data/raw] [--out_dir data/processed]
"""
import argparse
import json
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.utils import project_path  # noqa: E402

REQUIRED = ["peptide", "allele", "label", "neg_type", "split", "fold"]
OPTIONAL = ["protein", "protein_split", "group_id", "parent", "pmids", "n_studies", "first_date", "tier_pos_min",
            "n_flank", "c_flank", "resolved", "late", "ext_known"]      # n_flank, c_flank, resolved: chỉ có ở dataset v3 allele-free


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--datasets", nargs="+", required=True, help="tên bộ data, ứng với thư mục con của raw_dir")
    p.add_argument("--raw_dir", default="data/raw")
    p.add_argument("--out_dir", default="data/processed")
    p.add_argument("--inventory_dir", default="results/data_inventory")
    return p.parse_args()


def _allele_free(f) -> bool:
    """Dataset v3: cột allele toàn 'ANY' (đọc vài nghìn dòng đầu là đủ để nhận ra)."""
    return set(pd.read_csv(f, usecols=["allele"], nrows=5000).allele.unique()) == {"ANY"}


def prepare_one(ds: str, raw_dir: Path, out_dir: Path, inventory_dir: Path) -> dict:
    src, out = raw_dir / ds, out_dir / ds
    f = next((src / n for n in ("dataset.csv.gz", "dataset.csv") if (src / n).exists()), None)
    if f is None:
        raise SystemExit(f"Không thấy {src}/dataset.csv.gz. Đặt đầu ra của pipeline thu thập vào đó "
                         f"(xem scripts/data_pipeline/README.md).")
    if not (src / "hla_prot.fasta").exists() and not _allele_free(f):
        raise SystemExit(f"Không thấy {src}/hla_prot.fasta (IPD-IMGT/HLA: https://github.com/ANHIG/IMGTHLA, hla_prot.fasta).")
    out.mkdir(parents=True, exist_ok=True)
    (out / "splits").mkdir(exist_ok=True)

    df = pd.read_csv(f, low_memory=False)
    miss = [c for c in REQUIRED if c not in df.columns]
    if miss:
        raise SystemExit(f"{f} thiếu cột {miss}")
    df = df[REQUIRED + [c for c in OPTIONAL if c in df.columns]].copy()
    df["neg_type"] = df["neg_type"].replace({"N4": "N3"})
    assert df.peptide.str.len().between(8, 11).all(), "peptide phải dài 8 đến 11 (v1: toàn 9-mer, v2: 8 đến 11)"
    df["label"] = df["label"].astype("int8")
    df["fold"] = df["fold"].astype("int8")
    for c in ("pmids", "parent", "protein", "protein_split", "first_date"):
        if c in df:
            df[c] = df[c].astype("string")
    df.to_parquet(out / "dataset.parquet", index=False)
    if (src / "hla_prot.fasta").exists():
        shutil.copy(src / "hla_prot.fasta", out / "hla_prot.fasta")
    if (src / "panel_allele_table.csv").exists():
        shutil.copy(src / "panel_allele_table.csv", out / "panel_allele_table.csv")

    # splits/default.json: chỉ số dòng (theo thứ tự parquet) của train / valid / từng tập test
    dev = df.split == "dev"
    splits = {"train": df.index[dev & (df.fold == 1)].tolist(), "valid": df.index[dev & (df.fold == 0)].tolist()}
    for s in ("conv_test", "temporal", "allele_holdout", "test", "ext_test"):
        if (df.split == s).any():
            splits[s] = df.index[df.split == s].tolist()
    (out / "splits" / "default.json").write_text(json.dumps(splits))

    pos = df.label == 1
    by = lambda m: {str(k): int(v) for k, v in m.items()}      # noqa: E731
    stats = {
        "dataset": ds, "n_rows": int(len(df)), "n_alleles": int(df.allele.nunique()), "n_pos": int(pos.sum()),
        "peptide_length": by(df.peptide.str.len().value_counts()),
        "pos_by_length": by(df[pos].peptide.str.len().value_counts()),
        "pos_by_split_length": {s: by(g.peptide.str.len().value_counts()) for s, g in df[pos].groupby("split")},
        "rows_by_split_negtype": {s: by(g.neg_type.value_counts()) for s, g in df.groupby("split")},
        "pos_by_split": by(df[pos].split.value_counts()),
        "pos_per_allele": {s: by(g.allele.value_counts()) for s, g in df[pos].groupby("split")},
        "neg_per_pos": {s: round(float((~g.label.astype(bool)).sum() / max(1, g.label.sum())), 2) for s, g in df.groupby("split")},
        "n_studies": int(df.pmids.dropna().str.split(";").explode().nunique()) if "pmids" in df else None,
        "has_panel_table": (src / "panel_allele_table.csv").exists(),
    }
    print(f"[prepare_data] {ds}: {len(df):,} hàng, {stats['n_alleles']} allele, {stats['n_pos']:,} dương")
    return stats


def main():
    args = parse_args()
    raw_dir, out_dir = project_path(args.raw_dir), project_path(args.out_dir)
    inventory_dir = project_path(args.inventory_dir)
    inventory_dir.mkdir(parents=True, exist_ok=True)
    for ds in args.datasets:
        stats = prepare_one(ds, raw_dir, out_dir, inventory_dir)
        path = inventory_dir / f"{ds}_stats.json"
        path.write_text(json.dumps(stats, indent=2, ensure_ascii=False))
        print(f"[prepare_data] {ds}: xong -> {out_dir / ds}, thống kê -> {path}")


if __name__ == "__main__":
    main()
