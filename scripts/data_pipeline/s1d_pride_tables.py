# -*- coding: utf-8 -*-
"""
s1d_pride_tables.py — (v3 allele-free) trích danh sách peptide từ các bảng kết quả định danh tải từ PRIDE, để làm nguồn `ext_test`
(`AF_EXTERNAL` trong config.py). Không cần allele, nên dùng được cả dự án đa allele.

Mỗi dự án có định dạng riêng; mỗi hàm dưới đây là một bộ đọc. Mọi bộ đọc cùng quy tắc:
  * chỉ giữ peptide gồm 20 acid amin chuẩn; bỏ PSM có biến đổi khác oxy hoá Met (+15.995) và carbamidomethyl Cys (+57.021);
  * bỏ protein giả (`rev_`, `contam`), peptide chỉ từ chuột (nếu bảng ghi rõ loài);
  * KHÔNG tự lọc FDR lại: bảng của PEAKS / FragPipe / Spectronaut do tác giả xuất đã qua ngưỡng của họ (thường 1%); với PSM của FragPipe
    dùng thêm Probability >= 0.99 nếu có cột đó.
Đầu vào là thư mục `<root>/<PXD...>/`, đầu ra `<out>/<pxd>_peptides.csv` (cột peptide, n_rows, n_files, project) và `pride_tables_report.json`.

  python s1d_pride_tables.py --root pride1 --out out
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import re
from collections import defaultdict

import pandas as pd

AA = set("ACDEFGHIKLMNPQRSTVWY")
_ALLOWED_MASS = (15.9949, 57.0215)
_INLINE = re.compile(r"([A-Z])(\(([+-]?\d+\.?\d*)\))?")


def clean_inline(seq: str):
    """Peptide của PEAKS, biến đổi viết ngay sau residue: M(+15.99). Trả về chuỗi trần hoặc None nếu có biến đổi không cho phép."""
    out = []
    for m in _INLINE.finditer(str(seq)):
        out.append(m.group(1))
        if m.group(3) is not None and not any(abs(abs(float(m.group(3))) - x) < 0.03 for x in _ALLOWED_MASS):
            return None
    s = "".join(out)
    return s if s and set(s) <= AA else None


def mods_ok(text) -> bool:
    """Cột Assigned Modifications của FragPipe: rỗng, hoặc chỉ chứa khối lượng oxy hoá Met / carbamidomethyl Cys."""
    if text is None or (isinstance(text, float) and pd.isna(text)) or str(text).strip() in ("", "nan"):
        return True
    return all(any(abs(float(x) - m) < 0.03 for m in _ALLOWED_MASS) for x in re.findall(r"\d+\.\d+", str(text)))


def _fake(prot) -> bool:
    p = str(prot)
    return p.startswith("rev_") or "contam" in p.lower() or "CONT_" in p


def read_any(path, sheet=None):
    ext = os.path.splitext(path)[1].lower()
    if ext in (".xlsx", ".xls"):
        return pd.read_excel(path, sheet_name=sheet if sheet is not None else 0)
    return pd.read_csv(path, sep="\t" if ext == ".tsv" else ",", low_memory=False)


# ---------------- bộ đọc ---------------- #
def peaks(df):
    col = "Peptide"
    if col not in df:
        return []
    acc = df["Accession"].astype(str) if "Accession" in df else None
    out = []
    for i, p in enumerate(df[col].astype(str)):
        if acc is not None and _fake(acc.iat[i]):
            continue
        s = clean_inline(p)
        if s:
            out.append(s)
    return out


def fragpipe_peptide(df):
    col = "Peptide Sequence" if "Peptide Sequence" in df else "Sequence"
    if col not in df:
        return []
    prot = df["Protein"].astype(str) if "Protein" in df else None
    mod = df["Assigned Modifications"] if "Assigned Modifications" in df else None
    prob = pd.to_numeric(df["Probability"], errors="coerce") if "Probability" in df else None
    out = []
    for i, p in enumerate(df[col].astype(str)):
        if not set(p) <= AA or (prot is not None and _fake(prot.iat[i])) or (mod is not None and not mods_ok(mod.iat[i])):
            continue
        if prob is not None and prob.iat[i] < 0.99:
            continue
        out.append(p)
    return out


def fragpipe_psm(df):
    if "Peptide" not in df:
        return []
    prot = df["Protein"].astype(str) if "Protein" in df else None
    mod = df["Assigned Modifications"] if "Assigned Modifications" in df else None
    prob = pd.to_numeric(df["Probability"], errors="coerce") if "Probability" in df else None
    out = []
    for i, p in enumerate(df["Peptide"].astype(str)):
        if not set(p) <= AA or (prot is not None and _fake(prot.iat[i])) or (mod is not None and not mods_ok(mod.iat[i])):
            continue
        if prob is not None and prob.iat[i] < 0.99:
            continue
        out.append(p)
    return out


# (mã dự án) -> (mẫu tên file, bộ đọc, sheet hoặc None, ghi chú)
PROJECTS = {
    "PXD068731": ("*_peptide.csv", peaks, None, "PEAKS, AML sau lão hoá do thuốc"),
    "PXD068567": ("*_peptide.csv", peaks, None, "PEAKS, organoid ung thư thận/bàng quang"),
    "PXD061731": ("db.psms.csv", peaks, None, "PEAKS, DMG H3K27M"),
    "PXD066255": ("*.xlsx", peaks, "db.peptides", "PEAKS, HLA hoà tan huyết tương, ung thư gan"),
    "PXD078553": ("*.xlsx", peaks, "ALL", "PEAKS, u hắc tố: mô và huyết tương, mọi sheet"),
    "PXD062985": ("combined_peptides.tsv", fragpipe_peptide, None, "FragPipe, viêm khớp vảy nến"),
    "PXD065279": ("*combined_peptide.tsv", fragpipe_peptide, None, "FragPipe, MHC1-TIP (JY, A375, mảnh u...); bỏ pg_matrix"),
    "PXD070607": ("combined_peptide_*.tsv", fragpipe_peptide, None, "FragPipe, xenograft SW620 / MIAPaCa-2"),
    "PXD070941": ("psm_*.tsv", fragpipe_psm, None, "FragPipe PSM, U87 điều trị / vehicle"),
    "PXD069094": ("Supplementary_tables.xlsx", fragpipe_peptide, "WM3526", "FragPipe, WM3526 (sheet B16F10 là chuột: bỏ)"),
}


def run(root: str, out: str, only=None):
    os.makedirs(out, exist_ok=True)
    report = {}
    for acc, (pat, reader, sheet, note) in PROJECTS.items():
        if only and acc not in only:
            continue
        files = sorted(glob.glob(f"{root}/{acc}/{pat}"))
        files = [f for f in files if "de_novo" not in f and "pg_matrix" not in f and "protein" not in os.path.basename(f).lower()]
        cnt, nfiles = defaultdict(int), defaultdict(set)
        n_in = 0
        for f in files:
            sheets = [sheet]
            if sheet == "ALL":
                sheets = pd.ExcelFile(f).sheet_names
            for sh in sheets:
                df = read_any(f, sh)
                peps = reader(df)
                n_in += len(df)
                for p in peps:
                    cnt[p] += 1
                    nfiles[p].add(f"{os.path.basename(f)}:{sh}")
        rows = [dict(peptide=p, n_rows=c, n_files=len(nfiles[p]), project=acc) for p, c in sorted(cnt.items())]
        pd.DataFrame(rows).to_csv(f"{out}/{acc.lower()}_peptides.csv", index=False)
        lens = pd.Series([len(r["peptide"]) for r in rows]).value_counts().sort_index()
        in_range = int(lens[(lens.index >= 8) & (lens.index <= 11)].sum()) if len(lens) else 0
        report[acc] = dict(note=note, n_files=len(files), n_rows_in=int(n_in), n_peptides=len(rows), n_8_11=in_range,
                           frac_9mer=round(float(lens.get(9, 0)) / max(len(rows), 1), 3))
        print(acc, report[acc], flush=True)
    json.dump(report, open(f"{out}/pride_tables_report.json", "w"), indent=1)
    return report


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    run(a.root, a.out, a.only)
