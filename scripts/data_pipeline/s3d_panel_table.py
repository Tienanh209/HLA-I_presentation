# -*- coding: utf-8 -*-
"""
s3d_panel_table.py — (v2) bảng allele của panel đã chọn ở s3: lân cận gần nhất theo pseudosequence 34 vị trí rãnh.

Thay cho s3b_panel.py khi panel do s3 chọn (s3b chỉ làm việc với 9-mer và chọn panel theo cách khác).
Cột ra (panel/panel_allele_table.csv), đúng những cột `src/hla/loao.py` đọc:
  allele, n_pos, nn_allele, nn_dseq (số vị trí rãnh khác nhau với allele gần nhất TRONG panel), neighbour_type
  (twin: nn_dseq <= 2; isolated: >= 6; còn lại intermediate), locus.
Cần: datasets/final{v}/selection.json (s3), datasets/final{v}/allele_selection.csv (s3), datasets/raw/hla_prot.fasta.
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd

from config import dirs, is_done, make_cfg, mark_done
from s3b_panel import hamming_matrix, load_pseudoseqs, neighbour_type


def run(cfg: dict, twin_max: float = 2.0, iso_min: float = 6.0) -> pd.DataFrame:
    D = dirs(cfg)
    assert is_done(f"{D['final']}/s3.done.json"), "Chưa chạy s3_select"
    sel = json.load(open(f"{D['final']}/selection.json"))
    panel = sel["panel"]
    acs = pd.read_csv(f"{D['final']}/allele_selection.csv", index_col=0)
    ps = load_pseudoseqs(f"{D['raw']}/hla_prot.fasta", panel)
    miss = [a for a in panel if a not in ps]
    if miss:
        print(f"CẢNH BÁO: không tạo được pseudosequence cho {miss}: các allele này không có trong bảng (prepare_data sẽ bỏ chúng)")
    names = [a for a in panel if a in ps]
    Dm = hamming_matrix([ps[a] for a in names])
    np.fill_diagonal(Dm, np.inf)
    j = Dm.argmin(1)
    tab = pd.DataFrame({"allele": names, "nn_allele": [names[k] for k in j], "nn_dseq": Dm.min(1)}).set_index("allele")
    tab["neighbour_type"] = neighbour_type(tab.nn_dseq, twin_max, iso_min)
    tab["n_pos"] = acs.n_pos.reindex(tab.index).values
    tab["locus"] = tab.index.str.extract(r"HLA-([A-C])\*", expand=False).values
    os.makedirs(f"{D['final']}/panel", exist_ok=True)
    tab.to_csv(f"{D['final']}/panel/panel_allele_table.csv")
    print(f"{len(tab)} allele; loại lân cận: {tab.neighbour_type.value_counts().to_dict()}; locus: "
          f"{tab.locus.value_counts().to_dict()}")
    mark_done(f"{D['final']}/s3d.done.json", n_alleles=len(tab))
    return tab


if __name__ == "__main__":
    run(make_cfg())
