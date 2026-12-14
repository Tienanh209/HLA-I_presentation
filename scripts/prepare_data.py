"""Tiền xử lý data HLA-I presentation: raw -> data/processed/ + thống kê.

TODO: chưa chốt nguồn data. Khi chốt thì điền phần đọc raw ở dưới.
Quy ước giữ nguyên như các project khác:
  - đọc thẳng từ file nén/CSV trong data/raw/, không giải nén thủ công
  - ghi ra data/processed/<ds>/ (parquet) + data/processed/<ds>/splits/<mode>.json
  - ghi thống kê ra results/data_inventory/<ds>_stats.json để Claude đọc mà không cần mở data/

  python scripts/prepare_data.py --datasets <ds> [--raw_dir data/raw] [--out_dir data/processed]
"""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.utils import project_path  # noqa: E402


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--datasets", nargs="+", required=True, help="tên bộ data, ứng với thư mục con trong out_dir")
    p.add_argument("--raw_dir", default="data/raw")
    p.add_argument("--out_dir", default="data/processed")
    p.add_argument("--inventory_dir", default="results/data_inventory")
    return p.parse_args()


def prepare_one(ds: str, raw_dir: Path, out_dir: Path, inventory_dir: Path) -> dict:
    out = out_dir / ds
    out.mkdir(parents=True, exist_ok=True)
    (out / "splits").mkdir(exist_ok=True)

    # TODO: đọc raw của <ds> từ raw_dir, chuẩn hóa thành bảng peptide / allele / nhãn,
    #       ghi parquet vào out/, ghi splits/<mode>.json (train/valid/test theo chỉ số dòng).
    raise NotImplementedError(
        f"Chưa có code đọc raw cho '{ds}'. Điền phần này khi đã chốt nguồn data "
        f"(xem TODO trong {Path(__file__).name} và mục Data pipeline trong CLAUDE.md)."
    )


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
