# -*- coding: utf-8 -*-
"""Cấu hình. Mọi tham số của thí nghiệm nằm ở đây và chỉ ở đây."""
from __future__ import annotations

import difflib
import json
import os
from dataclasses import dataclass, field, fields

from ..utils import project_path

BIG_PLMS = ("150M", "650M", "esmc300m", "esmc600m", "protbert", "prott5")     # cần GPU
ALL_EXPERIMENTS = ["A", "B", "C", "D", "E", "F", "G", "H", "L"]


@dataclass
class Config:
    # ---- dữ liệu và nơi ghi kết quả ----
    dataset: str = "hla9mer_s2"         # thư mục con của data_dir (do scripts/prepare_data.py tạo)
    data_dir: str = "data/processed"    # trên Colab train.ipynb truyền /content/data (copy_data.sh)
    run_name: str = "stage1_gpu"        # kết quả vào results/<run_name>/ ; đổi tên khi đổi dataset hoặc PLM
    run: list = field(default_factory=lambda: ["A", "B", "C", "E", "L"])
    seeds: list = field(default_factory=lambda: [1, 2, 3])

    # ---- huấn luyện ----
    train_neg: str = "N2"
    max_train_rows: int = 300_000
    epochs: int = 10
    batch: int = 1024
    lr: float = 2e-3
    sklearn_rows: int = 50_000           # số hàng cho hồi quy logistic
    n_boot: int = 200
    min_per_allele_test: int = 50        # allele cần ít nhất ngần này dương trong tập test mới có dòng riêng

    # ---- PLM và cache ----
    plm: str | None = None               # PLM chính (A, C, D, E, F, H). None = 650M; thiết kế hiện tại: esmc600m
    plm_list: list = field(default_factory=lambda: ["protbert", "prott5", "150M", "650M", "esmc300m", "esmc600m"])   # thang của B (cùng thứ tự bảng)
    allow_cpu: bool = False              # False: không có GPU thì DỪNG (không âm thầm hạ xuống PLM nhỏ)
    hf_cache: str = "/content/hf"        # trọng số PLM. PHẢI là ổ cục bộ: safetensors 2,6 GB đọc qua Drive bị hỏng
    emb_dir: str = "/content/emb_cache"  # embedding đã tính (ổ cục bộ cho nhanh)
    cache_rows: int | None = 100_000     # số hàng dev vào pool cố định. None = không giới hạn.
                                         # NEG_RATIO 10 -> 20 nên nâng 50k -> 100k để giữ số dương trong pool gần như cũ
    cache_splits: list = field(default_factory=lambda: ["conv_test", "temporal", "allele_holdout"])
    cache_negs: list | None = None       # None = chỉ train_neg. D cần ["N1","N2","N3"]

    # ---- kiến trúc ----
    archs: list = field(default_factory=lambda: ["cnn", "mcnn", "convnext", "convnextv2", "bilstm", "gat", "gatv2"])   # classifier của C
    c_on_plm: bool = True                # True: mọi classifier của C chạy trên PLM chính (plm:<arch>#<plm chính>).
                                         # False: chạy trên one-hot, rồi hai classifier tốt nhất chạy lại trên PLM
    c_plm_archs: list | None = None      # chỉ khi c_on_plm=False; None = hai classifier reliant tốt nhất ở C
    b_arch: str = "main"                 # classifier của B: "main" (= cfg.main), tên kiến trúc, hoặc "mlp" (thiết kế cũ:
                                         # MLP với esmmean / esmpos / ohesmpos)
    main: str = "gatv2"                  # classifier dùng cho D, F, G, H
    heads: int = 4
    dmodel: int = 64
    gat_layers: int = 3
    gat_window: int = 2
    cnx_blocks: int = 3                  # số khối ConvNeXt (convnext, convnextv2)
    cnx_kernel: int = 7                  # kernel depthwise của ConvNeXt
    contact_json: str | None = None      # tuỳ chọn cho hgat: {"matrix": 9 hàng x 34 cột, 0/1}

    # ---- LOAO (thí nghiệm L) ----
    loao_models: list = field(default_factory=lambda: ["cnn!free", "cnn:id", "cnn!reliant"])
    loao_alleles: list | None = None
    loao_min_pos: int | None = None      # None = min_per_allele_test
    panel_table: str | None = None       # panel_allele_table.csv; None = <data_dir>/<dataset>/panel_allele_table.csv

    # ------------------------------------------------------------------ tiện ích
    @property
    def out_dir(self) -> str:
        return str(project_path(f"results/{self.run_name}"))

    @property
    def tables_dir(self) -> str:
        return f"{self.out_dir}/tables"

    @property
    def ds_dir(self) -> str:
        return str(project_path(self.data_dir) / self.dataset)

    @classmethod
    def make(cls, **overrides) -> "Config":
        """Gộp: giá trị mặc định < biến môi trường CFG_JSON < tham số truyền vào. Khoá không phân biệt hoa thường."""
        raw = {}
        if os.environ.get("CFG_JSON"):
            raw.update(json.loads(os.environ["CFG_JSON"]))
        raw.update(overrides)
        names = {f.name for f in fields(cls)}
        clean = {}
        for k, v in raw.items():
            kk = k.lower()
            if kk not in names:
                hint = difflib.get_close_matches(kk, names, n=1)
                raise ValueError(f"tham số lạ '{k}'" + (f" (ý bạn là '{hint[0]}'?)" if hint else ""))
            clean[kk] = v
        c = cls(**clean)
        c.validate()
        return c

    def validate(self):
        bad = [e for e in self.run if e not in ALL_EXPERIMENTS]
        assert not bad, f"thí nghiệm lạ {bad}; hợp lệ: {ALL_EXPERIMENTS}"
        assert self.train_neg in ("N1", "N2", "N3"), f"train_neg lạ: {self.train_neg}"
        assert self.main in ("cnn", "mcnn", "bilstm", "gat", "hgat", "gatv2", "hgatv2", "convnext", "convnextv2"), f"main lạ: {self.main}"
        assert self.dmodel % self.heads == 0, "dmodel phải chia hết cho heads"
        if "D" in self.run:
            negs = self.cache_negs or [self.train_neg]
            assert set(negs) >= {"N1", "N2", "N3"}, (
                "D cần pool cache có cả N1, N2, N3: đặt cache_negs=['N1','N2','N3'] và dùng run_name riêng")
