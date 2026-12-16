"""Đặt đầu ra của pipeline thu thập vào data/raw/<ds>/ (chạy trên Colab/Drive, không chạy ở local).

Nguồn (trong project trên Drive, do scripts/data_pipeline/ sinh ra) -> đích:
  datasets/final/dataset.csv.gz                 -> data/raw/<ds>/dataset.csv.gz
  datasets/raw/hla_prot.fasta                   -> data/raw/<ds>/hla_prot.fasta
  datasets/final/panel/panel_allele_table.csv   -> data/raw/<ds>/panel_allele_table.csv   (tuỳ chọn, cho thí nghiệm L)

Chỉ copy khi đích chưa có hoặc khác kích thước; --force để ghi đè. Không đọc nội dung dataset (file lớn, Drive đang stream).

  python scripts/stage_raw_data.py --dataset hla9mer_s2 [--source_dir datasets] [--force]
"""
import argparse
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from src.utils import project_path  # noqa: E402

# (đường dẫn trong source_dir, tên ở đích, bắt buộc?)
FILES = [
    ("final/dataset.csv.gz", "dataset.csv.gz", True),
    ("raw/hla_prot.fasta", "hla_prot.fasta", True),
    ("final/panel/panel_allele_table.csv", "panel_allele_table.csv", False),
]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dataset", default="hla9mer_s2")
    p.add_argument("--final_subdir", default="final", help="final (v1) hoặc final_v2")
    p.add_argument("--source_dir", default="datasets")
    p.add_argument("--raw_dir", default="data/raw")
    p.add_argument("--force", action="store_true")
    p.add_argument("--allele_free", action="store_true", help="dataset v3: không cần hla_prot.fasta và panel_allele_table.csv")
    a = p.parse_args()
    src_dir, dst_dir = project_path(a.source_dir), project_path(a.raw_dir) / a.dataset
    dst_dir.mkdir(parents=True, exist_ok=True)
    missing = []
    files = FILES[:1] if a.allele_free else FILES
    for rel, name, required in files:
        rel = rel.replace("final/", f"{a.final_subdir}/", 1)
        src, dst = src_dir / rel, dst_dir / name
        if not src.exists():
            (missing if required else []).append(str(src))
            print(f"[stage_raw_data] {'THIẾU' if required else 'bỏ qua (tuỳ chọn, không có)'}: {src}")
            continue
        if dst.exists() and dst.stat().st_size == src.stat().st_size and not a.force:
            print(f"[stage_raw_data] đã có {dst} ({dst.stat().st_size:,} byte)")
            continue
        shutil.copy2(src, dst)
        print(f"[stage_raw_data] copy {src} -> {dst} ({dst.stat().st_size:,} byte)")
    if missing:
        raise SystemExit(f"Thiếu file bắt buộc: {missing}. Kiểm tra pipeline thu thập đã chạy xong "
                         f"(scripts/data_pipeline/README.md).")


if __name__ == "__main__":
    main()
