"""Thí nghiệm K: so main với công cụ đã công bố trên CÙNG hàng test. Logic nằm trong src/hla/baselines.py.

  1. Xuất tập test (CPU, cần data đã prepare):
       python scripts/baselines.py export --run_name stage1_k --data_dir /content/data
  2. Chấm điểm bằng công cụ ngoài:
       python scripts/baselines.py mhcflurry --run_name stage1_k          # cần pip install mhcflurry + tải model
       # công cụ khác (NetMHCpan, MixMHCpred): chạy trên file test__*.csv (cột peptide, allele, allele_netmhcpan),
       # ghi scores__<tool>__<split>__<neg>.csv với cột row, score (điểm cao = có khả năng trình diện; %Rank thì đổi dấu)
  3. Tính chỉ số (cùng bootstrap với mô hình ta; chạy cả main trên các tập test này):
       python scripts/train.py --run K --run_name stage1_k --data_dir /content/data

Dùng cùng run_name ở cả ba bước. Cấu hình lấy từ configs/default.yaml (--set key=value để ghi đè).
"""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import yaml  # noqa: E402

from src.hla import baselines  # noqa: E402
from src.hla.data import Data  # noqa: E402
from src.hla.settings import Config  # noqa: E402
from src.utils import project_path  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("cmd", choices=["export", "mhcflurry"])
    p.add_argument("--config", default="configs/default.yaml")
    p.add_argument("--run_name", required=True)
    p.add_argument("--dataset")
    p.add_argument("--data_dir")
    p.add_argument("--set", nargs="*", default=[], metavar="KEY=VALUE")
    a = p.parse_args()

    over = yaml.safe_load(project_path(a.config).read_text()) if project_path(a.config).exists() else {}
    over = dict(over or {}, run_name=a.run_name)
    for k in ("dataset", "data_dir"):
        if getattr(a, k):
            over[k] = getattr(a, k)
    for kv in a.set:
        k, _, v = kv.partition("=")
        try:
            over[k] = json.loads(v)
        except json.JSONDecodeError:
            over[k] = v
    cfg = Config.make(**over)

    if a.cmd == "export":
        baselines.export_tests(cfg, Data(cfg))
    else:
        for split in cfg.k_splits:
            src = baselines.test_path(cfg, split, cfg.train_neg)
            if not Path(src).exists():
                print(f"thiếu {src}: chạy `export` trước")
                continue
            dst = f"{baselines.baseline_dir(cfg)}/scores{baselines.SEP}mhcflurry{baselines.SEP}{split}{baselines.SEP}{cfg.train_neg}.csv"
            baselines.mhcflurry_scores(src, dst)


if __name__ == "__main__":
    main()
