# -*- coding: utf-8 -*-
"""
s1_collect.py — thu thập dữ liệu TỪ NGUỒN GỐC: IEDB (peptide dương) + UniProt (proteome).

Không dùng tập đóng gói sẵn của bài báo nào.
Chạy MỘT LẦN và lâu (tệp IEDB khoảng 1 GB).

Nguyên tắc: giữ MỌI allele HLA-I, độ dài 8-11, mọi bản ghi mass-spec.
KHÔNG xoá dòng theo quyết định nhất thời — mọi loại trừ là một cột cờ,
để s3 lọc lại mà không phải tải và xử lý lại.

Ra (trong datasets/):
  raw/mhc_ligand_full.zip, raw/human_swissprot.fasta
  interim/ligands_all.csv.gz   một dòng cho mỗi (peptide, allele)
  interim/allele_table.csv     số dương theo allele x độ dài x tier
  interim/method_counts.csv    ĐỌC FILE NÀY trước khi tin quy tắc tier
  interim/source_check.json, columns_detected.json, length_histogram.csv
  interim/curation_log.csv, provenance.json, s1.done.json
"""
from __future__ import annotations

import glob
import gzip
import json
import os
import re
import urllib.request
import zipfile
from collections import Counter

import numpy as np
import pandas as pd

from config import AA, UA, Log, dirs, make_cfg, mark_done, read_fasta, sha256_of


# =========================================================================== #
#  Kiểm tra và tải nguồn
# =========================================================================== #

def probe(url, timeout=60) -> dict:
    """Lấy status, kích thước và 1 KB đầu mà KHÔNG tải cả tệp."""
    out = dict(url=url, ok=False, status=None, size_mb=None, kind="", error="")
    try:
        req = urllib.request.Request(url, headers={**UA, "Range": "bytes=0-1023"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            out["status"] = r.status
            head = r.read(1024)
            m = re.search(r"/(\d+)$", r.headers.get("Content-Range", ""))
            if m:
                out["size_mb"] = round(int(m.group(1)) / 1e6, 1)
            elif r.headers.get("Content-Length"):
                out["size_mb"] = round(int(r.headers["Content-Length"]) / 1e6, 1)
            if head[:4] == b"PK\x03\x04":
                out["kind"] = "zip"
            elif head[:2] == b"\x1f\x8b":
                out["kind"] = "gzip"
            elif head.lstrip()[:1] == b">":
                out["kind"] = "fasta"
            elif head.lstrip().lower().startswith((b"<!doctype", b"<html")):
                out["kind"] = "HTML (không phải tệp dữ liệu)"
            else:
                out["kind"] = "khác"
            out["ok"] = 200 <= r.status < 300
    except Exception as e:                                    # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {e}"
    return out


def download(url, dst, min_mb=1, must_zip=False) -> str:
    tmp = dst + ".part"
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=900) as r, \
         open(tmp, "wb") as f:
        total = int(r.headers.get("Content-Length") or 0)
        got, nxt = 0, 0
        while True:
            chunk = r.read(1 << 22)
            if not chunk:
                break
            f.write(chunk)
            got += len(chunk)
            if got >= nxt:
                print(f"   {got/1e6:,.0f}/{total/1e6:,.0f} MB", end="\r")
                nxt = got + 100_000_000
    ok = os.path.getsize(tmp) > min_mb * 1e6 and (not must_zip or zipfile.is_zipfile(tmp))
    if not ok:
        os.remove(tmp)
        raise RuntimeError("tệp tải về nhỏ bất thường hoặc không phải zip hợp lệ")
    os.replace(tmp, dst)
    return dst


# =========================================================================== #
#  Đọc IEDB — dò cột theo NỘI DUNG, không chỉ theo tên
# =========================================================================== #

def _open(path):
    if path.endswith(".zip"):
        z = zipfile.ZipFile(path)
        name = [n for n in z.namelist() if n.lower().endswith((".csv", ".tsv", ".txt"))][0]
        return z.open(name)
    if path.endswith(".gz"):
        return gzip.open(path, "rb")
    return open(path, "rb")


def read_header(path):
    """Export của IEDB có thể có 1 hoặc 2 dòng tiêu đề (nhóm + tên cột)."""
    with _open(path) as f:
        head = pd.read_csv(f, header=None, nrows=4, dtype=str, keep_default_na=False)
    one_row = sum(bool(re.fullmatch(r"[A-Z]{8,15}", str(v))) for v in head.iloc[1].tolist()) >= 1
    nh = 1 if one_row else 2
    if nh == 2:
        g = pd.Series(head.iloc[0].replace("", np.nan)).ffill().fillna("").tolist()
        names = [f"{a} | {b}" for a, b in zip(g, head.iloc[1])]
    else:
        names = head.iloc[0].tolist()
    seen, out = Counter(), []
    for n in names:
        seen[n] += 1
        out.append(n if seen[n] == 1 else f"{n}#{seen[n]}")
    return out, nh


def read_sample(path, names, nh, keep=0.02, seed=0):
    """Mẫu ngẫu nhiên khắp tệp: vài chục nghìn dòng đầu không đại diện."""
    r = np.random.default_rng(seed)
    with _open(path) as f:
        smp = pd.read_csv(f, header=None, names=names,
                          skiprows=lambda i: True if i < nh else r.random() > keep,
                          dtype=str, keep_default_na=False, low_memory=False)
    if len(smp) < 5000:
        with _open(path) as f:
            smp = pd.read_csv(f, header=None, names=names, skiprows=nh, nrows=200_000,
                              dtype=str, keep_default_na=False, low_memory=False)
    return smp


def _frac(s, pat):
    v = s[s != ""].head(3000)
    return 0.0 if len(v) == 0 else v.str.fullmatch(pat).mean()


def _frac_in(s, words):
    v = s[s != ""].head(3000)
    return 0.0 if len(v) == 0 else v.str.contains("|".join(words), case=False, regex=True).mean()


def _pick_method(sample):
    """Cột phương pháp assay: cột (không phải URL) có tỉ lệ chứa 'mass spec' cao nhất."""
    cand = []
    for c in sample.columns:
        v = sample[c]
        v = v[v != ""]
        if len(v) == 0 or v.str.startswith("http").mean() > 0.5:
            continue
        cand.append((v.str.contains("mass spec", case=False, regex=False).mean(),
                     bool(re.search(r"method|technique", c, re.I)), c))
    cand.sort(reverse=True)
    for f_, n_, c in cand[:5]:
        print(f"   ứng viên cột phương pháp: {f_:.4f} {n_!s:<5} {c}")
    return cand[0][2] if cand and cand[0][0] >= 0.002 else None


def detect(sample, override=None) -> dict:
    cols = sample.columns

    def pick(name_re, score, thr):
        cand = [(score(sample[c]), bool(re.search(name_re, c, re.I)), c) for c in cols]
        good = [x for x in cand if x[0] >= thr]
        if not good:
            return None
        good.sort(key=lambda x: (x[1], x[0]), reverse=True)
        return good[0][2]

    m = dict(
        peptide=pick(r"epitope.*(name|seq)", lambda s: _frac(s, r"[A-Z]{5,40}"), 0.6),
        allele=pick(r"mhc.*(name|restrict)|allele", lambda s: _frac(s, r"HLA-[A-Z0-9]+\*[0-9:]+.*"), 0.2),
        pmid=pick(r"pubmed|pmid", lambda s: _frac(s, r"\d{6,9}"), 0.5),
        qual=pick(r"qualitative", lambda s: _frac_in(s, ["^positive", "^negative"]), 0.5),
        method=_pick_method(sample),
        date=pick(r"date", lambda s: _frac(s, r"\d{4}([-/]\d{1,2}([-/]\d{1,2})?)?.*"), 0.5),
        objtype=pick(r"object type", lambda s: _frac_in(s, ["linear"]), 0.5),
        mhcclass=pick(r"mhc.*class|^class", lambda s: _frac(s, r"I{1,2}"), 0.5),
        modified=next((c for c in cols if re.search(r"modif", c, re.I)), None),
    )
    m.update(override or {})
    return m


def parse_dates(s):
    s = s.replace("", np.nan)
    try:
        return pd.to_datetime(s, errors="coerce", format="mixed")
    except Exception:                                          # noqa: BLE001
        return pd.to_datetime(s, errors="coerce")


_RE4 = re.compile(r"^HLA-([A-G])\*(\d{2,3}):(\d{2,3})")
_RESER = re.compile(r"^HLA-([A-G])\*?(\d{1,3})$")


def norm_allele(raw: str):
    """Trả về (tên chuẩn hoá, độ phân giải). Serotype như HLA-A2 KHÔNG suy ra được 4 chữ số."""
    m = _RE4.match(raw)
    if m:
        return f"HLA-{m.group(1)}*{m.group(2)}:{m.group(3)}", "four_digit"
    if _RESER.match(raw):
        return raw, "serotype"
    return raw, "other"


# =========================================================================== #
#  main
# =========================================================================== #

def run(cfg: dict) -> pd.DataFrame:
    D = dirs(cfg)
    L = Log()
    prov: dict = {}

    # ---------------- 1. kiểm tra nguồn ---------------- #
    print("== s1.1 Kiểm tra nguồn (chỉ tải 1 KB đầu mỗi URL) ==")
    chk = {"checked_at": str(pd.Timestamp.now().date()),
           "iedb": [probe(u) for u in cfg["IEDB_URLS"]],
           "uniprot": probe(cfg["PROTEOME_URL"])}
    for p in chk["iedb"] + [chk["uniprot"]]:
        good = p["ok"] and p["kind"] in ("zip", "gzip", "fasta")
        print(("OK  " if good else "LỖI"), p["url"][:88], "|", p["status"], p["kind"],
              p["size_mb"], "MB", p["error"][:70])
    json.dump(chk, open(f"{D['interim']}/source_check.json", "w"), indent=1)

    # ---------------- 2. tải ---------------- #
    print("\n== s1.2 Tải IEDB và UniProt ==")
    lig = cfg["LIGAND_FILE"] and f"{D['raw']}/{cfg['LIGAND_FILE']}"
    if not lig:
        c = [p for p in glob.glob(f"{D['raw']}/*") if p.lower().endswith((".zip", ".csv", ".gz"))]
        c = [p for p in c if "ligand" in os.path.basename(p).lower()] or c
        lig = max(c, key=os.path.getmtime) if c else None
    if lig is None:
        for p in chk["iedb"]:
            if not (p["ok"] and p["kind"] == "zip"):
                continue
            try:
                print("Tải IEDB:", p["url"], f"(~{p['size_mb']} MB)")
                lig = download(p["url"], f"{D['raw']}/mhc_ligand_full.zip", min_mb=50, must_zip=True)
                break
            except Exception as e:                             # noqa: BLE001
                print("  không tải được:", e)
        if lig is None:
            try:
                from google.colab import files
                print("\n>>> Chọn tệp MHC ligand assays đã tải tay từ IEDB (Database Export):")
                for name, data in files.upload().items():
                    lig = f"{D['raw']}/{name}"
                    open(lig, "wb").write(data)
            except Exception:                                  # noqa: BLE001
                pass
    assert lig and os.path.exists(lig), \
        f"Không có tệp ligand. Tải từ IEDB Database Export rồi đặt vào {D['raw']}/"
    print("Tệp ligand:", lig)
    d_dl = pd.Timestamp(os.path.getmtime(lig), unit="s").normalize()
    prov.update(ligand_file=lig, ligand_size_mb=round(os.path.getsize(lig) / 1e6, 1),
                ligand_sha256=sha256_of(lig), download_date=str(d_dl.date()))

    fa = f"{D['raw']}/human_swissprot.fasta"
    if not os.path.exists(fa):
        print("Tải proteome từ UniProt...")
        download(cfg["PROTEOME_URL"], fa, min_mb=5)
    ids, seqs = read_fasta(fa)
    print(f"Proteome: {len(ids):,} protein")
    prov.update(proteome_file=fa, proteome_sha256=sha256_of(fa),
                proteome_url=cfg["PROTEOME_URL"], n_proteins=len(ids))

    # ---------------- 3. đọc và lọc ---------------- #
    print("\n== s1.3 Đọc IEDB ==")
    names, nh = read_header(lig)
    COL = detect(read_sample(lig, names, nh), cfg["COLUMNS"])
    print(json.dumps(COL, indent=1, ensure_ascii=False))
    json.dump(COL, open(f"{D['interim']}/columns_detected.json", "w"), indent=1)
    miss = [k for k in ["peptide", "allele", "pmid", "qual", "method"] if COL.get(k) is None]
    assert not miss, (f"Không dò được cột {miss}. Xem columns_detected.json "
                      f"rồi đặt CFG['COLUMNS'] bằng tay.")

    use = list(dict.fromkeys(v for v in COL.values() if v))
    with _open(lig) as f:
        raw = pd.read_csv(f, header=None, names=names, skiprows=nh, usecols=use,
                          dtype=str, keep_default_na=False, low_memory=False)
    df = pd.DataFrame({k: raw[COL[k]].str.strip() for k in ["peptide", "allele", "pmid", "qual", "method"]})
    df["peptide"] = df.peptide.str.upper()
    for k in ["objtype", "mhcclass", "modified", "date"]:
        df[k] = raw[COL[k]].str.strip() if COL.get(k) else ""
    del raw
    L("0. dòng trong tệp ligand", len(df), reset=True)

    if COL.get("objtype"):
        df = df[df.objtype.str.contains("linear", case=False)]
        L("1. linear peptide", len(df))
    if COL.get("mhcclass"):
        df = df[df.mhcclass == "I"]
        L("2. MHC class I", len(df))

    hist = df.peptide.str.len().value_counts().sort_index()
    hist.rename_axis("length").rename("n_rows").to_csv(f"{D['interim']}/length_histogram.csv")
    df = df[df.peptide.str.len().isin(cfg["KEEP_LENGTHS"])]
    L(f"3. độ dài {cfg['KEEP_LENGTHS']}", len(df), "histogram đầy đủ ở length_histogram.csv")
    df = df[df.peptide.map(lambda s: set(s) <= AA)]
    L("4. chỉ 20 acid amin chuẩn", len(df))

    df["modified_flag"] = (df.modified != "").astype("int8") if COL.get("modified") else 0
    q = df.qual.str.lower()
    df["qlab"] = np.where(q.str.startswith("positive"), 1, np.where(q.str.startswith("negative"), 0, -1))
    df = df[df.qlab >= 0]
    L("5. có kết quả Positive/Negative", len(df))

    # ngày công bố — dòng thiếu ngày vẫn giữ, chỉ gắn cờ
    if COL.get("date"):
        df["date"] = parse_dates(df["date"])
    else:
        assert cfg["REFS_FILE"], "Tệp ligand không có cột ngày: đặt CFG['REFS_FILE'] (IEDB References)"
        rp = f"{D['raw']}/{cfg['REFS_FILE']}"
        rn, rnh = read_header(rp)
        rc = detect(read_sample(rp, rn, rnh, keep=0.3))
        assert rc.get("pmid") and rc.get("date"), f"References: không dò được cột PMID/ngày {rc}"
        with _open(rp) as f:
            refs = pd.read_csv(f, header=None, names=rn, skiprows=rnh,
                               usecols=[rc["pmid"], rc["date"]], dtype=str, keep_default_na=False)
        refs.columns = ["pmid", "date"]
        refs["date"] = parse_dates(refs["date"])
        df["date"] = df.pmid.map(refs.dropna().groupby("pmid").date.min())
    print(f"   (cờ) dòng chưa có ngày công bố: {int(df.date.isna().sum()):,}  "
          f"| chưa có PMID: {int((df.pmid == '').sum()):,}  -> giữ lại, s3/s4 mới lọc")

    # tier theo phương pháp assay
    def tier_of(m):
        for t, pat in cfg["TIER_RULES"]:
            if re.search(pat, m, re.I):
                return t
        return 3

    df["tier"] = df.method.map(tier_of)
    mc = (df.groupby(["method", "tier", "qlab"]).size().unstack("qlab", fill_value=0)
          .rename(columns={0: "negative", 1: "positive"}).reset_index()
          .sort_values(["tier", "positive"], ascending=[True, False]))
    mc.to_csv(f"{D['interim']}/method_counts.csv", index=False)
    print("\nPhương pháp assay theo tier (đầy đủ ở method_counts.csv):")
    print(mc.head(20).to_string(index=False))
    if (df.tier <= cfg["MAX_KEEP_TIER"]).sum() == 0:
        ms = df.method[df.method.str.contains("mass", case=False)].value_counts().head(15)
        raise AssertionError("Không dòng nào khớp TIER_RULES. Cột phương pháp: "
                             + str(COL.get("method")) + "\nGiá trị chứa 'mass':\n" + ms.to_string())
    df = df[df.tier <= cfg["MAX_KEEP_TIER"]]
    L(f"6. giữ mass-spec (tier <= {cfg['MAX_KEEP_TIER']})", len(df), reset=True)

    # allele
    lut = {a: norm_allele(a) for a in df.allele.unique()}
    df["allele_norm"] = df.allele.map(lambda a: lut[a][0])
    df["allele_resolution"] = df.allele.map(lambda a: lut[a][1])
    df["human_hla"] = df.allele.str.startswith("HLA-").astype("int8")
    print("Độ phân giải allele (số dòng):", df.allele_resolution.value_counts().to_dict())
    oth = df.loc[df.allele_resolution == "other", "allele"].value_counts()
    if len(oth):
        print(f"   {len(oth):,} giá trị allele KHÔNG chuẩn hoá được (s3 sẽ bỏ). 15 giá trị nhiều nhất:")
        for a, n in oth.head(15).items():
            print(f"      {n:>9,}  {a[:70]}")
        print("   Nếu thấy giá trị lẽ ra phải nhận dạng được, báo lại để sửa norm_allele().")
        oth.rename_axis("allele").rename("n_rows").to_csv(f"{D['interim']}/allele_unparsed.csv")

    # ---------------- 4. gộp theo (peptide, allele) ---------------- #
    keys = ["peptide", "allele_norm", "allele_resolution"]
    g = df.groupby(keys)
    agg = g.agg(length=("peptide", lambda x: len(x.iloc[0])), n_pos=("qlab", "sum"),
                n_rec=("qlab", "size"), tier_min=("tier", "min"), first_date=("date", "min"),
                human_hla=("human_hla", "max"), modified_any=("modified_flag", "max")).reset_index()
    agg["n_neg"] = agg.n_rec - agg.n_pos
    pm = (df[keys + ["pmid"]].drop_duplicates().groupby(keys).pmid
          .agg(lambda x: ";".join(sorted(set(x) - {""}))))
    agg = agg.merge(pm.rename("pmids").reset_index(), on=keys, how="left")
    agg["n_studies"] = agg.pmids.fillna("").map(lambda s: 0 if not s else s.count(";") + 1)
    pt = df[df.qlab == 1].groupby(keys).tier.min().rename("tier_pos_min").reset_index()
    agg = agg.merge(pt, on=keys, how="left")
    agg["conflict"] = ((agg.n_pos > 0) & (agg.n_neg > 0)).astype("int8")
    agg = agg.rename(columns={"allele_norm": "allele"})
    L("7. cặp (peptide, allele) duy nhất", len(agg), reset=True)
    print(f"   (cờ) cặp vừa dương vừa âm ở nguồn khác: {int(agg.conflict.sum()):,} "
          f"-> giữ lại, s3 mới loại")
    agg.to_csv(f"{D['interim']}/ligands_all.csv.gz", index=False)

    # ---------------- 5. bảng allele ---------------- #
    pos = agg[(agg.n_pos > 0) & (agg.conflict == 0)]
    rows = []
    for tmax in (1, 2):
        p = pos[pos.tier_pos_min <= tmax]
        ex = p[["allele", "length", "pmids"]].assign(pmid=p.pmids.fillna("").str.split(";")).explode("pmid")
        ex = ex[ex.pmid != ""]
        cnt = ex.groupby(["allele", "length", "pmid"]).size()
        t = p.groupby(["allele", "length"]).size().rename("n_pos").to_frame()
        t["n_studies"] = cnt.groupby(level=[0, 1]).size().reindex(t.index).fillna(0).astype(int)
        t["top_study_share"] = (cnt.groupby(level=[0, 1]).max() / t.n_pos).reindex(t.index).round(3)
        t["tier_max"] = tmax
        rows.append(t.reset_index())
    at = pd.concat(rows, ignore_index=True)
    at["allele_resolution"] = at.allele.map(agg.drop_duplicates("allele")
                                            .set_index("allele").allele_resolution)
    at.sort_values(["tier_max", "length", "n_pos"], ascending=[True, True, False]) \
      .to_csv(f"{D['interim']}/allele_table.csv", index=False)

    L.save(f"{D['interim']}/curation_log.csv")
    prov["config"] = dict(cfg)
    json.dump(prov, open(f"{D['interim']}/provenance.json", "w"), indent=1, default=str)
    mark_done(f"{D['interim']}/s1.done.json", n_pairs=int(len(agg)),
              ligand_sha256=prov["ligand_sha256"], download_date=prov["download_date"])
    print(f"\ns1 xong: {len(agg):,} cặp (peptide, allele). Chạy tiếp s2_proteins.")
    return agg


if __name__ == "__main__":
    run(make_cfg())
