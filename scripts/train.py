"""Chạy thí nghiệm Stage 1 (A B C D E F G H L). Logic nằm trong src/hla/; file này chỉ đọc tham số và gọi run().

  python scripts/train.py --smoke_test                       # data_sample/, CPU, vài giây-phút (chạy ở local)
  python scripts/train.py --plan --run A B C E L             # in kế hoạch, không huấn luyện
  python scripts/train.py --config configs/default.yaml --run_name stage1_gpu --run A B C E L --data_dir /content/data
  python scripts/train.py --run C --set main=gat seeds=[1] epochs=5

Thứ tự ưu tiên tham số: mặc định < configs/*.yaml < biến môi trường CFG_JSON < dòng lệnh (--set thắng --seeds/--run).
Log: results/<run_name>/train.log. Kết quả: results/<run_name>/metrics.csv (+ summary.csv, các bảng khác).
Chạy lại cùng run_name thì tự bỏ qua phần đã xong (khoá exp, model, test_set, seed).
"""
import argparse
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import yaml  # noqa: E402

from src.hla.runner import run  # noqa: E402
from src.hla.settings import Config  # noqa: E402
from src.utils import git_commit_hash, project_path, setup_logger  # noqa: E402

# smoke test: data giả, mọi thí nghiệm, CPU, PLM giả ('fake'), rất ít bước. Chỉ kiểm tra code chạy thông.
SMOKE = dict(dataset="sample", data_dir="data_sample/processed", run_name="smoke_test",
             run=["A", "B", "C", "D", "E", "F", "G", "H", "K", "L", "T"], seeds=[1], epochs=1, n_boot=10,
             min_per_allele_test=5, loao_min_pos=5, max_train_rows=3000, sklearn_rows=3000,
             cache_rows=None, cache_negs=["N1", "N2", "N3"], allow_cpu=True, batch=256,
             archs=["cnn", "mcnn", "convnext", "convnextv2", "bilstm", "gat", "gatv2", "hgat", "hgatv2"], main="gatv2",
             anchor_reps=1, anchor_max_pos=20, tune_grid={"layers": [1], "dmodel": [32], "heads": [8], "lr": [0.001]})


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--smoke_test", action="store_true", help="chạy nhanh trên data_sample/ (CPU, PLM giả)")
    p.add_argument("--plan", action="store_true", help="chỉ in kế hoạch")
    p.add_argument("--config", default="configs/default.yaml")
    p.add_argument("--run_name")
    p.add_argument("--dataset")
    p.add_argument("--data_dir")
    p.add_argument("--run", nargs="+", help="thí nghiệm: A B C D E F G H L")
    p.add_argument("--seeds", nargs="+", type=int)
    p.add_argument("--set", nargs="*", default=[], metavar="KEY=VALUE", help="ghi đè tham số Config (value là JSON)")
    return p.parse_args()


def main():
    a = parse_args()
    over = {}
    cfg_path = project_path(a.config)
    if cfg_path.exists() and not a.smoke_test:
        over.update(yaml.safe_load(cfg_path.read_text()) or {})
    if a.smoke_test:
        over.update(SMOKE)
    for k in ("run_name", "dataset", "data_dir", "run", "seeds"):
        if getattr(a, k) is not None:
            over[k] = getattr(a, k)
    for kv in a.set:
        k, _, v = kv.partition("=")
        try:
            over[k] = json.loads(v)
        except json.JSONDecodeError:
            over[k] = v

    if a.smoke_test:
        # embedding giả ghi vào thư mục local (mặc định /content/emb_cache chỉ có trên Colab); chạy lại từ đầu mỗi lần
        over["emb_dir"] = str(project_path("results/smoke_test/emb_cache"))
        shutil.rmtree(project_path("results/smoke_test"), ignore_errors=True)
    cfg = Config.make(**over)
    out = Path(cfg.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    logger = setup_logger(out / "train.log")
    log = lambda *x: logger.info(" ".join(str(i) for i in x))   # noqa: E731
    log(f"commit {git_commit_hash()} | cmd: {' '.join(sys.argv)}")
    if a.smoke_test and not (project_path(cfg.data_dir) / cfg.dataset / "dataset.parquet").exists():
        raise SystemExit("Chưa có data_sample/processed. Chạy: python data_sample/make_sample.py rồi lệnh prepare "
                         "trong data_sample/README.md.")
    S = run(cfg=cfg, plan=a.plan, log=log)
    if a.smoke_test:
        if S.failures:
            raise SystemExit(f"SMOKE TEST THẤT BẠI: {len(S.failures)} việc bị bỏ vì lỗi (xem 'CẢNH BÁO' ở trên).")
        log("SMOKE TEST XONG (kết quả vô nghĩa về khoa học: data giả, embedding giả).")


if __name__ == "__main__":
    main()
