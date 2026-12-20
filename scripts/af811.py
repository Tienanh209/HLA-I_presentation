"""Plan, export, run or summarize the HLA-AF811 benchmark."""
import argparse
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import yaml

from src.hla import baselines
from src.hla.af811_plan import DECOYS, by_fit, matrix
from src.utils import project_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["plan", "audit", "prepare", "embeddings", "export", "mhcflurry", "transhla",
                                          "netmhcpan", "run", "summary"])
    parser.add_argument("--config", default="configs/af811.yaml")
    parser.add_argument("--data-dir")
    parser.add_argument("--run-dir")
    parser.add_argument("--seed", type=int)
    profile = parser.add_mutually_exclusive_group()
    profile.add_argument("--quick", action="store_true", help="Use the quick-check budget and a separate run directory")
    profile.add_argument("--epochs", type=int, help="Explicit epoch budget for a benchmark run")
    parser.add_argument("--cohorts-dir", help="Directory for prepared AF811 cohort row indexes")
    parser.add_argument("--groups", nargs="+", choices=sorted({job.group for job in matrix()}))
    parser.add_argument("--device", choices=["cuda", "cpu", "mps"])
    parser.add_argument("--fasta", help="Human reference proteome used to build the source pool")
    parser.add_argument("--embedding-models", nargs="+", help="Embedding tags from the YAML contexts mapping")
    parser.add_argument("--netmhcpan-bin", default="netMHCpan")
    parser.add_argument("--netmhcpan-runtime")
    args = parser.parse_args()
    settings = yaml.safe_load(project_path(args.config).read_text())
    run_name = settings["run_name"] + ("_quick" if args.quick else "")
    out = project_path(args.run_dir or f"results/{run_name}")
    ds = project_path(args.data_dir or settings["data_dir"]) / settings["dataset"]
    cohorts_dir = project_path(args.cohorts_dir) if args.cohorts_dir else ds.parent / "hla_af811"
    seeds = [0, *sorted(set(settings["core_seeds"]) | set(settings["other_seeds"]))]
    if args.seed is not None:
        if args.seed not in seeds:
            parser.error(f"Expected one of {seeds}")
        seeds = [args.seed]
    elif args.quick:
        seeds = [0, 1] if args.command == "export" else [1]
    epochs = settings["quick_epochs"] if args.quick else args.epochs
    if args.command == "run" and any(seeds) and (epochs is None or epochs < 1):
        parser.error("Set --quick for the 10-epoch check or --epochs for the benchmark")
    if args.command == "plan":
        for seed in seeds:
            print(f"\nSeed {seed}" + (" (zero-shot)" if seed == 0 else ""))
            planned = by_fit(seed, settings["core_seeds"], settings["other_seeds"], args.groups)
            for fit, jobs in planned.items():
                print(f"  {fit.backend:10} {fit.model:32} {fit.train_decoy:5} {fit.context:11} "
                      + ", ".join(f"{job.group}[{'/'.join(job.test_decoys)}]" for job in jobs))
        return
    if args.command == "embeddings":
        contexts = settings["contexts"]
        models = args.embedding_models or list(contexts)
        if set(models) - contexts.keys():
            parser.error(f"Expected embedding tags from {list(contexts)}")
        index = ds / "af811_ctx_index"
        if args.fasta:
            subprocess.run([sys.executable, str(project_path("scripts/build_ctx.py")),
                            "--dataset_dir", str(ds), "--fasta", args.fasta,
                            "--out_subdir", index.name], check=True)
        if any(model != "bare" for model in models) and not (index / "ctx_proteins.json").is_file():
            parser.error("Pass --fasta to build the protein index before embedding")
        for model in models:
            if model == "bare":
                cmd = ["embed_bare.py", "--dataset_dir", str(ds), "--out_subdir", contexts[model]]
            else:
                cmd = ["embed_proteins.py", "--ctx_dir", str(index), "--model", model,
                       "--train_pool", str(ds / "dataset.parquet"), "--out_dir", str(ds / contexts[model])]
            subprocess.run([sys.executable, str(project_path("scripts") / cmd[0]), *cmd[1:]], check=True)
        return
    from src.hla.af811_run import run_seed, summarize, verify_run, verify_training

    if args.command == "summary":
        summarize(out)
        return
    external = SimpleNamespace(out_dir=str(out), k_splits=["val", "test_pool", "ext_test_pool"], k_negs=DECOYS,
                               train_neg="N1")
    if args.command == "netmhcpan":
        baselines.netmhcpan_scores_af(external, args.netmhcpan_bin, args.netmhcpan_runtime)
        return
    if args.command == "mhcflurry":
        baselines.mhcflurry_scores_af(external)
        return
    if args.command == "transhla":
        baselines.transhla_scores(external)
        return

    from src.hla.af811_data import AF811Data
    from src.hla.af811_external import export_zero, retrain_inputs
    from src.hla.af811_cohorts import load_cohorts, prepare_cohorts

    data = AF811Data(ds, settings["decoy_convention"])
    if args.command == "prepare":
        prepare_cohorts(cohorts_dir, data, settings)
        return
    if (cohorts_dir / "manifest.json").is_file():
        load_cohorts(cohorts_dir, data)
    if args.command == "audit":
        for split in ("val", "test", "ext_test", "ext_novel", "ext_known"):
            ratios = (10,) if split == "val" else (10, 20, 1)
            for neg in DECOYS:
                for ratio in ratios:
                    frame = data.evaluation(split, neg, ratio)
                    npos = int(frame.label.sum())
                    print(f"{split:12} {neg} 1:{ratio:2} {npos:8,} + {len(frame)-npos:9,} | chance={npos/len(frame):.5f}")
        return
    verify_run(out, settings, ds / "dataset.parquet")
    if args.command == "export":
        if 0 in seeds:
            export_zero(external, data)
        for seed in (s for s in seeds if s):
            for neg in DECOYS:
                retrain_inputs(out / "retrain" / f"seed_{seed}" / neg, data, neg, seed)
        return

    import torch
    from threadpoolctl import threadpool_limits

    device = torch.device(args.device or ("cuda" if torch.cuda.is_available() else "cpu"))
    if any(seeds):
        verify_training(out, epochs)
    settings["epochs"] = epochs
    if device.type == "cpu":
        torch.set_num_threads(min(8, torch.get_num_threads()))
    missing = []
    with threadpool_limits(limits=8):
        for seed in seeds:
            missing.extend(run_seed(out, settings, data, external, seed, device, args.groups))
    summarize(out)
    if missing:
        print(json.dumps(missing, indent=2), file=sys.stderr)
        raise SystemExit(f"{len(missing)} model runs are waiting for scores or dependencies")


if __name__ == "__main__":
    main()
