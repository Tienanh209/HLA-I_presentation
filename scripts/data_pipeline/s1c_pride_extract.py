# -*- coding: utf-8 -*-
"""
s1c_pride_extract.py — (v2) trích bảng peptide (peptide, allele) từ kết quả tìm kiếm của hai dự án PRIDE đơn allele
công bố sau 2024, để làm nguồn `ext_test` cho s1b. Không có logic nào khác.

  PXD073207 (Nat Commun 2026): 45 file pepXML CHƯA lọc FDR, của 10 dòng tế bào đơn allele (allele ghi trong tên file,
      ví dụ ..._A0201_...). Protein có tiền tố `rev_` là decoy; `germline_sp` là người; `serum_`, `contam_workflow_`
      là chất nhiễm; `FDA01_Target_*` là protein Cas ngoại lai. Ở đây tự kiểm soát FDR bằng target-decoy:
      mỗi file lấy hit hạng 1 của từng phổ, xếp theo `expect` tăng dần, q-value = (decoy/target) tích luỹ đơn điệu,
      giữ target có q <= FDR (mặc định 1%). Bỏ PSM có biến đổi khác oxy hoá Met, bỏ peptide chỉ khớp chất nhiễm hoặc Cas.
  PXD051538 (Viruses 2024): `combined_peptide.tsv` của FragPipe (đã lọc), mẫu C1 = HLA-A*11:01 và C2 = HLA-A*02:01
      (theo SDRF; file SDRF trên PRIDE chỉ tải được 4096 byte đầu nên các mẫu H1-H10 chưa biết allele và BỊ BỎ).
      Chỉ giữ peptide có protein người (`_HUMAN`), bỏ peptide có biến đổi.

Ra: <out>/pxd073207_mono.csv, <out>/pxd051538_mono.csv (cột peptide, allele, n_psm, n_files, q_min, source) và
<out>/pride_extract_report.json (số đếm, FDR ước tính ở mức peptide).
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import re
import xml.etree.ElementTree as ET
from collections import defaultdict

AA = set("ACDEFGHIKLMNPQRSTVWY")
NS = "{http://regis-web.systemsbiology.net/pepXML}"
OX_M = 15.9949


def _allowed_mods(hit) -> bool:
    """Chỉ chấp nhận oxy hoá Met (khối lượng +15.995)."""
    mi = hit.find(NS + "modification_info")
    if mi is None:
        return True
    for m in mi.findall(NS + "mod_aminoacid_mass"):
        pos = int(m.get("position")) - 1
        mass = float(m.get("mass"))
        pep = hit.get("peptide")
        if not (pep[pos] == "M" and abs(mass - (131.0405 + OX_M)) < 0.05):
            return False
    return True


def _category(proteins):
    """('decoy' | 'human' | 'contam' | 'cas')."""
    targets = [p for p in proteins if not p.startswith("rev_")]
    if not targets:
        return "decoy"
    if any(p.startswith("germline_") for p in targets):
        return "human"
    if any(p.startswith("FDA01_Target") for p in targets):
        return "cas"
    return "contam"


def read_pepxml(path):
    """Danh sách (expect, hyperscore, peptide, category, allowed_mods) của hit hạng 1 mỗi phổ."""
    out = []
    for _, el in ET.iterparse(path, events=("end",)):
        if el.tag != NS + "spectrum_query":
            continue
        hit = el.find(f"{NS}search_result/{NS}search_hit")
        if hit is not None and hit.get("hit_rank") == "1":
            sc = {s.get("name"): float(s.get("value")) for s in hit.findall(NS + "search_score")}
            prots = [hit.get("protein")] + [a.get("protein") for a in hit.findall(NS + "alternative_protein")]
            out.append((sc.get("expect", 1e9), sc.get("hyperscore", 0.0), hit.get("peptide"), _category(prots), _allowed_mods(hit)))
        el.clear()
    return out


def fdr_filter(psms, fdr):
    """Target-decoy trên hit hạng 1 (đã gồm cả decoy). Trả về (target PSM đạt q <= fdr, số decoy dưới ngưỡng)."""
    psms = sorted(psms, key=lambda x: (x[0], -x[1]))
    d = t = 0
    fd = []
    for p in psms:
        if p[3] == "decoy":
            d += 1
        else:
            t += 1
        fd.append(d / max(t, 1))
    q, m = [0.0] * len(fd), 1e9
    for i in range(len(fd) - 1, -1, -1):          # q-value đơn điệu
        m = min(m, fd[i])
        q[i] = m
    keep = [(p, q[i]) for i, p in enumerate(psms) if p[3] != "decoy" and q[i] <= fdr]
    n_dec = sum(1 for i, p in enumerate(psms) if p[3] == "decoy" and q[i] <= fdr)
    return keep, n_dec


def extract_pxd073207(src, fdr=0.01):
    files = sorted(glob.glob(f"{src}/*.pepXML"))
    per = defaultdict(lambda: dict(n_psm=0, files=set(), q=1.0))
    rep = dict(n_files=len(files), per_file={})
    dec_pep = defaultdict(set)
    for f in files:
        name = os.path.basename(f)
        m = re.search(r"_([ABC])(\d{2})(\d{2})_", name)
        if not m:
            continue
        allele = f"HLA-{m.group(1)}*{m.group(2)}:{m.group(3)}"
        psms = read_pepxml(f)
        keep, n_dec = fdr_filter([p for p in psms if p[4] or p[3] == "decoy"], fdr)
        n_keep = 0
        for (exp, hs, pep, cat, ok), q in keep:
            if cat != "human" or not set(pep) <= AA:
                continue
            e = per[(allele, pep)]
            e["n_psm"] += 1
            e["files"].add(name)
            e["q"] = min(e["q"], q)
            n_keep += 1
        rep["per_file"][name] = dict(allele=allele, n_hits=len(psms), n_target_psm_fdr=len(keep), n_decoy_below=n_dec, n_human_kept=n_keep)
    rows = [dict(peptide=p, allele=a, n_psm=e["n_psm"], n_files=len(e["files"]), q_min=round(e["q"], 5), source="PXD073207")
            for (a, p), e in sorted(per.items())]
    return rows, rep


def extract_pxd051538(src, sample_allele=None):
    sample_allele = sample_allele or {"C1": "HLA-A*11:01", "C2": "HLA-A*02:01"}
    per = {}
    n_rows = 0
    for r in csv.DictReader(open(f"{src}/combined_peptide.tsv"), delimiter="\t"):
        n_rows += 1
        pep = r["Sequence"]
        if "_HUMAN" not in r["Protein"] or r["Assigned Modifications"] or not set(pep) <= AA:
            continue
        for s, allele in sample_allele.items():
            cnt = sum(float(r.get(f"{s}_{k} Spectral Count") or 0) for k in (1, 2))
            if cnt > 0:
                e = per.setdefault((allele, pep), dict(n_psm=0, files=0, q=1.0))
                e["n_psm"] += int(cnt)
                e["files"] += 1
                e["q"] = min(e["q"], 1 - float(r["Probability"]))
    rows = [dict(peptide=p, allele=a, n_psm=e["n_psm"], n_files=e["files"], q_min=round(e["q"], 5), source="PXD051538")
            for (a, p), e in sorted(per.items())]
    return rows, dict(n_rows=n_rows, samples=sample_allele)


def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["peptide", "allele", "n_psm", "n_files", "q_min", "source"])
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pxd073207")
    ap.add_argument("--pxd051538")
    ap.add_argument("--out", required=True)
    ap.add_argument("--fdr", type=float, default=0.01)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    report = {}
    if a.pxd073207:
        rows, rep = extract_pxd073207(a.pxd073207, a.fdr)
        write_csv(f"{a.out}/pxd073207_mono.csv", rows)
        al = defaultdict(int)
        for r in rows:
            al[r["allele"]] += 1
        rep.update(n_pairs=len(rows), pairs_per_allele=dict(al))
        report["PXD073207"] = rep
        print("PXD073207:", len(rows), "cặp (peptide, allele);", dict(al))
    if a.pxd051538:
        rows, rep = extract_pxd051538(a.pxd051538)
        write_csv(f"{a.out}/pxd051538_mono.csv", rows)
        al = defaultdict(int)
        for r in rows:
            al[r["allele"]] += 1
        rep.update(n_pairs=len(rows), pairs_per_allele=dict(al))
        report["PXD051538"] = rep
        print("PXD051538:", len(rows), "cặp (peptide, allele);", dict(al))
    json.dump(report, open(f"{a.out}/pride_extract_report.json", "w"), indent=1)


if __name__ == "__main__":
    main()
