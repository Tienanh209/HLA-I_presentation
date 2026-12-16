# -*- coding: utf-8 -*-
"""
s1b_external.py — (v2) đưa nguồn ngoài IEDB vào `ligands_all.csv.gz` TRƯỚC khi chạy s2, và kiểm tra trùng với IEDB.

Chạy sau s1_collect, trước s2_proteins. Chạy lại được nhiều lần: luôn dựng lại từ bản gốc `ligands_all_iedb.csv.gz`
(s1b sao bản gốc ra lần đầu), nên đổi danh sách nguồn rồi chạy lại là đủ.

Nguồn khai báo trong CFG["EXTERNAL"] (xem config.py). Mỗi nguồn là một bảng CSV/TSV có cột peptide và allele
(allele có thể ghi HLA-A*02:01, HLA-A02:01 hay A*02:01; không suy ra được từ serotype). Hai vai trò:
  train     vào dữ liệu như IEDB: cặp (peptide, allele) đã có thì gộp thêm PMID và ngày; chưa có thì thêm dòng mới.
  ext_test  CHỈ để kiểm tra: chỉ giữ cặp CHƯA có trong IEDB (kể cả bản ghi âm), gắn ext_test=1. s3 không dùng chúng để
            chọn panel hay pool; s4 đưa chúng vào split `ext_test` nếu protein nguồn không thuộc train/val.

Báo cáo trước khi tin: với mỗi nguồn, bao nhiêu cặp đã có sẵn trong IEDB (nếu gần hết thì nguồn không thêm gì mới),
và số dương IEDB mang đúng PMID khai báo (kiểm tra bài đó đã nằm trong IEDB chưa).

Ra: interim/ligands_all.csv.gz (thêm cột `ext_test`, `source`), interim/external_report.csv, interim/s1b.done.json
"""
from __future__ import annotations

import json
import os
import re
import shutil

import numpy as np
import pandas as pd

from config import AA, dirs, make_cfg, mark_done
from s1_collect import norm_allele

_ALLELE_COLON = re.compile(r"^(?:HLA-)?([A-G])\*?(\d{2,3}):(\d{2,3})")
_ALLELE_COMPACT = re.compile(r"^(?:HLA-)?([A-G])\*?(\d{2})(\d{2})$")        # A0101 (Sarkizova 2020)


def clean_allele(a: str) -> str:
    """HLA-A02:01 / A*02:01 / HLA-A*02:01 / A0201 -> HLA-A*02:01 (không đổi nếu không nhận ra)."""
    a = str(a).strip()
    m = _ALLELE_COLON.match(a) or _ALLELE_COMPACT.match(a)
    return f"HLA-{m.group(1)}*{m.group(2)}:{m.group(3)}" if m else a


def read_source(path: str, src: dict, keep_lengths) -> pd.DataFrame:
    sep = "\t" if path.endswith((".tsv", ".tsv.gz", ".txt")) else ","
    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
    for k in ("peptide", "allele"):
        col = src.get(k, k)
        assert col in df.columns, f"{path}: không có cột '{col}' (cột hiện có: {list(df.columns)[:12]})"
    out = pd.DataFrame({"peptide": df[src.get("peptide", "peptide")].str.strip().str.upper(),
                        "allele_raw": df[src.get("allele", "allele")].str.strip()})
    out["allele"] = out.allele_raw.map(clean_allele)
    n0 = len(out)
    out = out[out.peptide.str.len().isin(keep_lengths) & out.peptide.map(lambda s: set(s) <= AA)]
    res = out.allele.map(lambda a: norm_allele(a)[1])
    out = out[res == "four_digit"].drop_duplicates(["peptide", "allele"]).reset_index(drop=True)
    print(f"   {src['name']}: {n0:,} dòng -> {len(out):,} cặp (peptide, allele) hợp lệ "
          f"({out.allele.nunique()} allele, độ dài {sorted(out.peptide.str.len().unique().tolist())})")
    return out


def run(cfg: dict) -> pd.DataFrame:
    D = dirs(cfg)
    cur = f"{D['interim']}/ligands_all.csv.gz"
    orig = f"{D['interim']}/ligands_all_iedb.csv.gz"
    if not os.path.exists(orig):
        # chép toàn bộ đầu ra của s1 sang thư mục interim của bản này (s1 không chạy lại); bản v1 không bị đổi
        src_dir = D["interim_src"]
        assert os.path.exists(f"{src_dir}/ligands_all.csv.gz"), f"Chưa chạy s1_collect ({src_dir})"
        if os.path.abspath(src_dir) != os.path.abspath(D["interim"]):
            for fn in os.listdir(src_dir):
                if os.path.isfile(f"{src_dir}/{fn}") and not os.path.exists(f"{D['interim']}/{fn}"):
                    shutil.copy2(f"{src_dir}/{fn}", f"{D['interim']}/{fn}")
        shutil.copy2(cur, orig)
        print(f"đã sao bản gốc IEDB: {orig}")
    agg = pd.read_csv(orig, dtype={"pmids": str}, parse_dates=["first_date"])
    agg["ext_test"] = 0
    agg["source"] = "iedb"
    key = agg.set_index(["peptide", "allele"]).index
    iedb_pairs = set(key)
    iedb_pos = set(agg.loc[agg.n_pos > 0, ["peptide", "allele"]].itertuples(index=False, name=None))
    report = []

    # IEDB đã chứa bài nào: đếm dương theo PMID (căn cứ để quyết nguồn ngoài có thêm gì không)
    pm = agg[agg.n_pos > 0].assign(pmid=lambda d: d.pmids.fillna("").str.split(";")).explode("pmid")
    pm = pm[pm.pmid != ""].groupby("pmid").size().sort_values(ascending=False)
    print(f"IEDB: {len(agg):,} cặp, {int((agg.n_pos > 0).sum()):,} cặp dương, {len(pm):,} PMID có dương")

    new_rows = []
    for src in cfg.get("EXTERNAL", []):
        assert src.get("role") in ("train", "ext_test"), f"{src.get('name')}: role phải là train hoặc ext_test"
        path = f"{D['raw']}/{src['path']}"
        assert os.path.exists(path), f"Không thấy {path}. Tải/đặt tệp rồi chạy lại."
        ext = read_source(path, src, cfg["KEEP_LENGTHS"])
        pmid = str(src.get("pmid") or f"EXT:{src['name']}")
        date = pd.Timestamp(src["date"]) if src.get("date") else pd.NaT
        pairs = list(zip(ext.peptide, ext.allele))
        in_pos = sum(x in iedb_pos for x in pairs)
        in_any = sum(x in iedb_pairs for x in pairs)
        in_pmid = int(pm.get(pmid, 0))
        report.append(dict(name=src["name"], role=src["role"], n_pairs=len(pairs), already_in_iedb_positive=in_pos,
                           already_in_iedb_any=in_any, iedb_positives_with_this_pmid=in_pmid, pmid=pmid))
        print(f"   {src['name']} ({src['role']}): {in_pos:,}/{len(pairs):,} cặp đã là dương trong IEDB "
              f"({100 * in_pos / max(1, len(pairs)):.1f}%); IEDB có {in_pmid:,} cặp dương mang PMID {pmid}")
        if src["role"] == "ext_test":
            ext = ext[[x not in iedb_pairs for x in pairs]]
            print(f"      ext_test: giữ {len(ext):,} cặp chưa có trong IEDB")
        else:
            both = pd.MultiIndex.from_frame(ext[["peptide", "allele"]])
            hit = both.isin(key)
            if hit.any():                                   # gộp thêm PMID, ngày vào cặp đã có
                idx = agg.set_index(["peptide", "allele"]).index.get_indexer(both[hit])
                for i in idx:
                    ps = set(str(agg.at[agg.index[i], "pmids"]).split(";")) - {"", "nan"}
                    ps.add(pmid)
                    agg.at[agg.index[i], "pmids"] = ";".join(sorted(ps))
                    agg.at[agg.index[i], "n_studies"] = len(ps)
                    d0 = agg.at[agg.index[i], "first_date"]
                    agg.at[agg.index[i], "first_date"] = date if pd.isna(d0) else (min(d0, date) if pd.notna(date) else d0)
                    agg.at[agg.index[i], "n_pos"] = max(1, int(agg.at[agg.index[i], "n_pos"]))
            ext = ext[~hit]
        for r in ext.itertuples():
            new_rows.append(dict(peptide=r.peptide, allele=r.allele, allele_resolution="four_digit",
                                 length=len(r.peptide), n_pos=1, n_rec=1, n_neg=0, tier_min=1, tier_pos_min=1,
                                 first_date=date, human_hla=1, modified_any=0, pmids=pmid, n_studies=1, conflict=0,
                                 ext_test=int(src["role"] == "ext_test"), source=src["name"]))
    if new_rows:
        agg = pd.concat([agg, pd.DataFrame(new_rows)], ignore_index=True)
    agg["ext_test"] = agg.ext_test.astype("int8")
    agg.to_csv(cur, index=False)
    pd.DataFrame(report).to_csv(f"{D['interim']}/external_report.csv", index=False)
    mark_done(f"{D['interim']}/s1b.done.json", n_sources=len(cfg.get("EXTERNAL", [])), n_added=len(new_rows),
              n_ext_test=int(agg.ext_test.sum()))
    print(f"\ns1b xong: thêm {len(new_rows):,} cặp ({int(agg.ext_test.sum()):,} ext_test). Chạy tiếp s2_proteins.")
    return agg


if __name__ == "__main__":
    run(make_cfg())
