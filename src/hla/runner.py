# -*- coding: utf-8 -*-
"""Chạy toàn bộ: cấu hình -> dữ liệu -> từng seed -> từng thí nghiệm -> tóm tắt."""
from __future__ import annotations

import json
import os
import warnings

import numpy as np
import torch

from .data import Data
from .experiments import print_plan, run_experiment
from .loao import LOAO
from .models import Session
from .plm import PLM_H, PLMStore
from .results import ResultStore
from .settings import BIG_PLMS, Config
from .summary import summarize

PLM_EXPERIMENTS = {"A", "B"}      # luôn dùng PLM; các thí nghiệm còn lại chỉ dùng PLM khi main_input=plm


def apply_device_policy(cfg, gpu, log, plan=False):
    """Không có GPU thì DỪNG, trừ khi allow_cpu. Tránh chạy nhầm PLM giả hoặc nhỏ mà tưởng là 650M."""
    if cfg.plm is None:
        cfg.plm = "650M" if (gpu or not cfg.allow_cpu) else "fake"
    plm_exps = PLM_EXPERIMENTS | (set("CDEFGHKLRT") if cfg.main_input == "plm" else set())
    if gpu or not (set(cfg.run) & plm_exps):
        return
    if plan:
        log("(không có GPU: chỉ in kế hoạch; chạy thật cần GPU)")
        return
    big = sorted({t for t in [cfg.plm] + list(cfg.plm_list) if t in BIG_PLMS})
    if big and not cfg.allow_cpu:
        raise SystemExit(
            f"KHÔNG CÓ GPU, nhưng kế hoạch cần PLM lớn {big}. Bật GPU (Runtime > Change runtime type > T4) rồi "
            f"chạy lại. Chỉ để thử code trên CPU: đặt allow_cpu=true (PLM giả tag 'fake', chỉ để gỡ lỗi).")
    if cfg.allow_cpu:
        if cfg.plm in BIG_PLMS:
            cfg.plm = "fake"
        cfg.plm_list = [t for t in cfg.plm_list if t not in BIG_PLMS] or ["fake"]
        cfg.sklearn_rows = min(cfg.sklearn_rows, 30_000)
        log(f"CẢNH BÁO: CPU, allow_cpu=true. PLM chính = {cfg.plm}, thang B = {cfg.plm_list}. "
            f"Embedding GIẢ, chỉ để gỡ lỗi code: không dùng kết quả này.")


def run(cfg=None, plan=False, log=print, **overrides):
    warnings.filterwarnings("ignore")
    cfg = cfg or Config.make(**overrides)
    gpu = torch.cuda.is_available()
    dev = torch.device("cuda" if gpu else "cpu")
    log("thiết bị:", dev, torch.cuda.get_device_name(0) if gpu else f"({os.cpu_count()} luồng CPU)")
    if not gpu:
        torch.set_num_threads(os.cpu_count() or 2)
    apply_device_policy(cfg, gpu, log, plan)
    log(f"run_name={cfg.run_name} | thí nghiệm {cfg.run} | seed {cfg.seeds} | PLM chính {cfg.plm} | "
        f"thang B {cfg.plm_list} | main {cfg.main}")

    os.makedirs(cfg.out_dir, exist_ok=True)
    os.makedirs(cfg.tables_dir, exist_ok=True)
    data = Data(cfg, log)
    idf = f"{cfg.out_dir}/dataset_id.txt"
    if os.path.exists(idf) and open(idf).read().strip() != data.dataset_id:
        raise SystemExit(f"DATASET ĐÃ ĐỔI ({open(idf).read().strip()} -> {data.dataset_id}). "
                         f"Đổi run_name hoặc xoá {cfg.out_dir} rồi chạy lại, để kết quả cũ không lẫn vào.")
    if plan:
        sizes = ", ".join(f"{t} {len(data.peptides) * 9 * PLM_H.get(t, 640) * 2 / 1e9:.2f} GB"
                          for t in dict.fromkeys([cfg.plm] + list(cfg.plm_list)))
        log(f"\ncache embedding ước tính ({len(data.peptides):,} peptide): {sizes}")
    else:
        open(idf, "w").write(data.dataset_id)
        json.dump(cfg.__dict__, open(f"{cfg.out_dir}/config.json", "w"), indent=1, default=str)

    store = ResultStore(f"{cfg.out_dir}/metrics.csv")
    S = Session(cfg, data, PLMStore(cfg, dev, data.peptides, log), store, dev, log)
    S.set_seed(cfg.seeds[0])
    if plan:
        print_plan(S)
        return S

    loao = LOAO(S) if "L" in cfg.run else None
    for sd in cfg.seeds:
        S.set_seed(sd)
        for code in cfg.run:
            if code == "L":
                loao.run_seed()
            else:
                run_experiment(S, code)
    if loao:
        loao.tables()
    S.plm.free()
    summarize(S)
    log(f"\nĐã lưu: {cfg.out_dir}/metrics.csv và summary.csv (chạy lại sẽ bỏ qua dòng đã xong)")
    if S.failures:
        log(f"CẢNH BÁO: {len(S.failures)} việc bị bỏ vì lỗi (xem dòng 'bỏ ...' ở trên):")
        for what, err in S.failures:
            log(f"   {what}: {err}")
    return S
