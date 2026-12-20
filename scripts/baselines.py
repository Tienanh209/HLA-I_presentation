"""CLI baseline cho pipeline allele-aware lưu trữ. HLA-AF811 dùng scripts/af811.py."""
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
    p.add_argument("cmd", choices=["export", "mhcflurry", "transhla", "netmhcpan", "eval"])
    p.add_argument("--config", default="configs/default.yaml")
    p.add_argument("--run_name", required=True)
    p.add_argument("--dataset")
    p.add_argument("--data_dir")
    p.add_argument("--mode", choices=["auto", "af", "allele"], default="auto",
                   help="mhcflurry: auto tự nhận diện từ cột allele ('ANY' -> af)")
    p.add_argument("--chunk_size", type=int, default=50_000, help="mhcflurry_af: số (peptide, flank) mỗi lô")
    p.add_argument("--batch_size", type=int, default=512, help="transhla: kích thước batch GPU")
    p.add_argument("--netmhcpan_bin", default="netMHCpan")
    p.add_argument("--netmhcpan_runtime", type=Path, help="Platform directory for the standalone binary")
    p.add_argument("--netmhcpan_chunk_size", type=int, default=2048)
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
    elif a.cmd == "netmhcpan":
        if a.netmhcpan_chunk_size < 1:
            p.error("--netmhcpan_chunk_size must be positive")
        baselines.netmhcpan_scores_af(cfg, a.netmhcpan_bin, a.netmhcpan_runtime,
                                     chunk_size=a.netmhcpan_chunk_size, overwrite=a.overwrite)
    elif a.cmd == "eval":
        baselines.evaluate_external(cfg, Data(cfg))


if __name__ == "__main__":
    main()
