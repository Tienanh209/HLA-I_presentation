"""Thí nghiệm K: so với công cụ đã công bố (MHCflurry 2.0, TransHLA, NetMHCpan...) trên CÙNG hàng test.

Luồng cho nhánh allele-free (`configs/af_k_baselines.yaml`):
  1. Xuất tập test (CPU, nhanh):
       python scripts/baselines.py export --config configs/af_k_baselines.yaml --run_name af_k_baselines --data_dir /content/data
  2. Chấm MHCflurry 2.0 (tự sinh cả `mhcflurry_ap` allele-free và `mhcflurry_a12` max 12 supertype alleles):
       python scripts/baselines.py mhcflurry --config configs/af_k_baselines.yaml --run_name af_k_baselines
  3. Chấm TransHLA_I (GPU, HuggingFace `SkywalkerLu/TransHLA_I`):
       python scripts/baselines.py transhla --config configs/af_k_baselines.yaml --run_name af_k_baselines
  4. Tính chỉ số AUPRC / AUROC / rec@P0.9 + bootstrap (không cần train lại mô hình ta):
       python scripts/baselines.py eval --config configs/af_k_baselines.yaml --run_name af_k_baselines --data_dir /content/data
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
    p.add_argument("cmd", choices=["export", "mhcflurry", "transhla", "eval"])
    p.add_argument("--config", default="configs/default.yaml")
    p.add_argument("--run_name", required=True)
    p.add_argument("--dataset")
    p.add_argument("--data_dir")
    p.add_argument("--mode", choices=["auto", "af", "allele"], default="auto",
                   help="mhcflurry: auto tự nhận diện từ cột allele ('ANY' -> af)")
    p.add_argument("--chunk_size", type=int, default=50_000, help="mhcflurry_af: số (peptide, flank) mỗi lô")
    p.add_argument("--batch_size", type=int, default=512, help="transhla: kích thước batch GPU")
    p.add_argument("--overwrite", action="store_true", help="ghi đè file điểm đã có")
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
    elif a.cmd == "mhcflurry":
        mode = a.mode
        if mode == "auto":
            items = baselines._exported_items(cfg)
            if not items:
                raise SystemExit(f"Thiếu file test__*.csv trong {baselines.baseline_dir(cfg)}: chạy `export` trước.")
            import pandas as pd
            al0 = set(pd.read_csv(items[0][2], usecols=["allele"], nrows=200)["allele"].unique())
            mode = "af" if al0 == {"ANY"} else "allele"
        if mode == "af":
            baselines.mhcflurry_scores_af(cfg, chunk_size=a.chunk_size, overwrite=a.overwrite)
        else:
            for split in cfg.k_splits:
                for neg in baselines.k_negs(cfg):
                    src = baselines.test_path(cfg, split, neg)
                    if not Path(src).exists():
                        print(f"thiếu {src}: chạy `export` trước")
                        continue
                    dst = baselines.score_path(cfg, "mhcflurry", split, neg)
                    if a.overwrite or not Path(dst).exists():
                        baselines.mhcflurry_scores(src, dst)
    elif a.cmd == "transhla":
        baselines.transhla_scores(cfg, batch_size=a.batch_size, overwrite=a.overwrite)
    elif a.cmd == "eval":
        baselines.evaluate_external(cfg, Data(cfg))


if __name__ == "__main__":
    main()
