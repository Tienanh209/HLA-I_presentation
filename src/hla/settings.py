# -*- coding: utf-8 -*-
"""Cấu hình. Mọi tham số của thí nghiệm nằm ở đây và chỉ ở đây."""
from __future__ import annotations

import difflib
import json
import os
from dataclasses import dataclass, field, fields

from ..utils import project_path

BIG_PLMS = ("150M", "650M", "esmc300m", "esmc600m", "protbert", "prott5")     # cần GPU
ALL_EXPERIMENTS = ["A", "B", "C", "D", "E", "F", "G", "H", "K", "L", "T"]


@dataclass
class Config:
    # ---- dữ liệu và nơi ghi kết quả ----
    dataset: str = "hla9mer_s2"         # thư mục con của data_dir (do scripts/prepare_data.py tạo)
    data_dir: str = "data/processed"    # trên Colab train.ipynb truyền /content/data (copy_data.sh)
    run_name: str = "stage1_gpu"        # kết quả vào results/<run_name>/ ; đổi tên khi đổi dataset hoặc PLM
    primary_split: str = "conv_test"     # tập test chính; dataset v3 allele-free: "test" (gồm cũ và mới); test_pre / test_post là phần cũ / mới
    run: list = field(default_factory=lambda: ["A", "B", "C", "E", "L"])
    seeds: list = field(default_factory=lambda: [1, 2, 3])

    lengths: list = field(default_factory=lambda: [9])   # độ dài peptide dùng; dataset v2 có 8-11, nhưng mô hình hiện tại cố định 9
                                                         # (nets/plm/features giả định 9 vị trí). Mô hình độ dài biến thiên: giai đoạn sau.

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
    cache_splits: list = field(default_factory=lambda: ["conv_test", "temporal", "allele_holdout", "test", "ext_test"])   # ext_test chỉ có ở dataset v2
    cache_negs: list | None = None       # None = chỉ train_neg. D cần ["N1","N2","N3"]

    # ---- kiến trúc ----
    archs: list = field(default_factory=lambda: ["cnn", "mcnn", "convnext", "convnextv2", "bilstm", "gat", "gatv2"])   # classifier của C
    c_plm_archs: list | None = None      # C: chạy lại thêm các classifier này trên PLM chính (khi main_input=onehot); None = không
    b_arch: str = "main"                 # classifier của B: "main" (= cfg.main), tên kiến trúc, hoặc "mlp" (thiết kế cũ:
                                         # MLP với esmmean / esmpos / ohesmpos)
    main_input: str = "onehot"           # đầu vào của main ở C, D, E, F, G, H, L, T: "onehot" hoặc "plm" (= PLM chính `plm`).
                                         # A và B luôn so sánh đầu vào theo thiết kế riêng của chúng
    e_archs: list | None = None          # E: kiến trúc so sánh free / id / reliant; None = [main]
    anchor_reps: int = 3                 # G: số lần đột biến ngẫu nhiên mỗi vị trí
    anchor_max_pos: int = 150            # G: tối đa số dương mỗi allele (chặn số peptide phải embed tạm)
    main: str = "gatv2"                  # classifier dùng cho D, F, G, H
    heads: int = 4
    dmodel: int = 64
    gat_layers: int = 3
    gat_window: int = 2
    gat_dropout: float = 0.1             # dropout trên trọng số attention của GAT/GATv2/HGAT
    ffn_mult: int = 2                    # FFN sau attention rộng gấp bao nhiêu lần dmodel
    head_hidden: int = 128               # độ rộng lớp ẩn của head MLP cuối (BiLSTM dùng chung làm kích thước LSTM)
    head_dropout: float = 0.2
    embed_dim: int = 32                  # chiều embedding đầu vào của peptide (trước khi lên dmodel)
    weight_decay: float = 0.0
    cnx_blocks: int = 3                  # số khối ConvNeXt (convnext, convnextv2)
    cnx_kernel: int = 7                  # kernel depthwise của ConvNeXt
    contact_json: str | None = None      # tuỳ chọn cho hgat: {"matrix": 9 hàng x 34 cột, 0/1}

    # ---- LOAO (thí nghiệm L) ----
    loao_models: list | None = None      # None = main ở free, id, reliant (đầu vào theo main_input)
    loao_alleles: list | None = None
    loao_min_pos: int | None = None      # None = min_per_allele_test
    panel_table: str | None = None       # panel_allele_table.csv; None = <data_dir>/<dataset>/panel_allele_table.csv

    # ---- K: so với công cụ đã công bố (src/hla/baselines.py) ----
    k_splits: list = field(default_factory=lambda: ["conv_test", "temporal", "allele_holdout"])   # tập test dùng cho K

    tune_alleles: list = field(default_factory=lambda: ["reliant", "free"])   # T: quét ở các chế độ allele nào

    # ---- T: quét siêu tham số của main (từng tham số một quanh giá trị mặc định; chọn theo AUPRC validation) ----
    tune_grid: dict = field(default_factory=lambda: {
        "layers": [1, 2, 4], "heads": [1, 2, 8], "dmodel": [32, 128, 256], "window": [1, 4, 8],
        "gat_dropout": [0.0, 0.2, 0.3], "head_hidden": [64, 256], "head_dropout": [0.0, 0.4],
        "lr": [0.0005, 0.001, 0.005], "weight_decay": [0.0001, 0.001]})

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
        assert self.main_input in ("onehot", "plm"), f"main_input lạ: {self.main_input}"
        assert list(self.lengths) == [9], (f"lengths={self.lengths}: nets/plm/features hiện giả định đúng 9 vị trí, nên chỉ chạy được "
                                            f"[9]. Dataset v2 (8-11) cần mô hình độ dài biến thiên (giai đoạn GINE).")
        assert self.dmodel % self.heads == 0, "dmodel phải chia hết cho heads"
        from .models import HP_KEYS
        bad = [k for k in self.tune_grid if k not in HP_KEYS]
        assert not bad, f"tune_grid có khoá lạ {bad}; hợp lệ: {sorted(HP_KEYS)}"
        if "D" in self.run:
            negs = self.cache_negs or [self.train_neg]
            assert set(negs) >= {"N1", "N2", "N3"}, (
                "D cần pool cache có cả N1, N2, N3: đặt cache_negs=['N1','N2','N3'] và dùng run_name riêng")
