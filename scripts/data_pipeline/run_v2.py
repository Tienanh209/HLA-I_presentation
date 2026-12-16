# -*- coding: utf-8 -*-
"""
run_v2.py — chạy các bước dựng dataset v2 (8-11-mer, nhiều allele, nguồn ngoài). Chỉ gọi các module s*; không có logic riêng.

  python run_v2.py --steps s1b s2 s3            # chạy từng đoạn, đọc báo cáo rồi mới chạy tiếp
  python run_v2.py --steps s3d s4
  python run_v2.py --steps s1b s2 s3 s3d s4 --set MIN_POS_PER_ALLELE=300 NEG_RATIO=10

Thứ tự: s1b (nguồn ngoài, kiểm tra trùng IEDB) -> s2 (map protein, gom cụm) -> s3 (chọn panel, chia theo cụm; ĐỌC bảng [6.0]
rồi chốt ngưỡng) -> s3d (bảng lân cận allele) -> s4 (decoy, kiểm tra). Kết quả ở datasets/interim_v2 và datasets/final_v2;
bản v1 (datasets/interim, datasets/final) không bị đụng tới. s1 không cần chạy lại (dùng đầu ra v1).
Tham số: scripts/data_pipeline/config.py; --set KEY=JSON để ghi đè (BASE, NEG_RATIO, EXTERNAL, ...).
"""
import argparse
import importlib
import json

from config import make_cfg

STEPS = {"s1b": "s1b_external", "s2": "s2_proteins", "s3": "s3_select", "s3d": "s3d_panel_table", "s4": "s4_build",
         "s3af": "s3_select_af", "s4af": "s4_build_af"}      # s3af, s4af: v3 allele-free, chạy với --set VERSION=_v3


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--steps", nargs="+", required=True, choices=list(STEPS))
    ap.add_argument("--set", nargs="*", default=[], metavar="KEY=JSON")
    a = ap.parse_args()
    over = {}
    for kv in a.set:
        k, _, v = kv.partition("=")
        try:
            over[k] = json.loads(v)
        except json.JSONDecodeError:
            over[k] = v
    cfg = make_cfg(**over)
    for st in a.steps:
        print(f"\n######## {st} ########")
        importlib.import_module(STEPS[st]).run(cfg)


if __name__ == "__main__":
    main()
