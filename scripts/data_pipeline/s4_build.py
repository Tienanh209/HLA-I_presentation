# -*- coding: utf-8 -*-
"""
s4_build.py — sinh decoy, dựng dataset cuối, kiểm tra rò rỉ.

Thay đổi quan trọng so với bản chia theo peptide:
  N1 (ngẫu nhiên từ proteome) chỉ lấy từ protein CÙNG TẬP. Nếu lấy từ cả
  proteome thì decoy của test có thể đến từ protein train, và chia theo
  protein mất tác dụng.

Dataset mang hai bộ cột song song:
  protein_split  train / val / test          — tự mô tả
  split, fold    dev / conv_test / temporal / allele_holdout — `experiments.py` đọc trực tiếp
                 (fold 0 = protein val, fold 1 = protein train, -1 = test)

Ra (trong datasets/final/):
  dataset.csv.gz, curation_log.csv, validation_report.txt, s4.done.json
"""
from __future__ import annotations

import json
import os
import shutil

import numpy as np
import pandas as pd

from config import AA, H, Log, dirs, is_done, make_cfg, mark_done, read_fasta


def run(cfg: dict) -> pd.DataFrame:
    D = dirs(cfg)
    assert is_done(f"{D['final']}/s3.done.json"), "Chưa chạy s3_select"
    sel = json.load(open(f"{D['final']}/selection.json"))
    prov = json.load(open(f"{D['interim']}/provenance.json"))
    Lhs = list(sel.get("lengths") or [sel["length"]])      # selection.json của v1 chỉ có "length"
    SEED, K = sel["seed"], cfg["NEG_RATIO"]
    NEST = bool(cfg.get("NESTED_FILTER", True))
    panel, hold = sel["panel"], sel["holdout"]
    T, E = pd.Timestamp(sel["T"]), pd.Timestamp(sel["E"])
    LOG = Log()

    # Đổi NEG_RATIO thì dataset.csv.gz đổi hẳn (decoy khác, số hàng khác): lưu bản cũ thành *_neg<K>.* trước khi ghi đè,
    # để các lần chạy cũ (dataset_id trong results/) vẫn truy vết được. Bản dựng đầu (chưa ghi neg_ratio) dùng K = 10.
    prev = is_done(f"{D['final']}/s4.done.json")
    old_k = prev.get("neg_ratio", 10) if prev else None
    if prev and old_k != K:
        for fn in ("dataset.csv.gz", "validation_report.txt", "curation_log.csv"):
            src = f"{D['final']}/{fn}"
            stem, ext = fn.split(".", 1)
            dst = f"{D['final']}/{stem}_neg{old_k}.{ext}"
            if os.path.exists(src) and not os.path.exists(dst):
                shutil.copy2(src, dst)
                print(f"đã lưu bản NEG_RATIO={old_k}: {dst}")

    agg = pd.read_csv(f"{D['interim']}/ligands_all.csv.gz", dtype={"pmids": str},
                      parse_dates=["first_date"])
    pmap = pd.read_csv(f"{D['interim']}/protein_map.csv.gz")
    psplit = pd.read_csv(f"{D['final']}/protein_split.csv").set_index("protein")
    ids, seqs = read_fasta(prov["proteome_file"])
    idx_of = {a: i for i, a in enumerate(ids)}

    # mọi peptide từng là dương ở BẤT KỲ allele / tier / độ phân giải nào -> không được làm decoy
    global_pos = set(agg.loc[agg.n_pos > 0, "peptide"])
    print(f"Peptide dương đã quan sát (mọi allele, mọi độ dài): {len(global_pos):,}")

    # ---------------- 1. phần dương ---------------- #
    base = agg[agg.length.isin(Lhs) & (agg.n_pos > 0) & (agg.conflict == 0)
               & (agg.tier_pos_min <= sel["max_pos_tier"])
               & (agg.allele_resolution == "four_digit") & (agg.human_hla == 1)
               & agg.allele.isin(panel)]
    pm = pmap[pmap.length.isin(Lhs) & (pmap.get("promiscuous", 0) == 0)][
        ["peptide", "protein", "proteins", "group_id"]]
    base = base.merge(pm, on="peptide", how="inner")
    ext_flag = base["ext_test"] if "ext_test" in base else pd.Series(0, index=base.index)
    pe = base[ext_flag == 1].copy()                  # nguồn ngoài chỉ để kiểm tra (s1b), xử lý riêng bên dưới
    p = base[ext_flag == 0]
    LOG(f"1. cặp dương, panel {len(panel)} allele, độ dài {Lhs}, có protein nguồn", len(p), reset=True)
    p = p.assign(protein_split=p.protein.map(psplit.split)).dropna(subset=["protein_split"])
    LOG("2. protein nằm trong pool đã chia", len(p))
    p = p.dropna(subset=["first_date"])
    LOG("3. có ngày công bố", len(p))
    p = p[p.first_date <= E]
    LOG(f"4. công bố trước E = {E.date()}", len(p))
    is_hold = p.allele.isin(hold)
    late = p.first_date > T
    keep = (p.protein_split == "test") | (~is_hold & ~late)
    LOG("5. bỏ dữ liệu sau T / allele holdout ở protein train-val", int(keep.sum()),
        "phần bỏ chỉ là không dùng, s1 vẫn giữ")
    p = p[keep].copy()
    p["is_ext"] = 0
    if len(pe):
        # ext_test: chỉ giữ cặp nằm trên group KHÔNG thuộc train/val (không rò rỉ protein), và peptide chưa từng là dương ở nơi khác
        gsplit = {int(g): v for g, v in json.load(open(f"{D['final']}/splits.json")).items()}
        gs_ = pe.group_id.map(lambda g: gsplit.get(int(g)))
        n0 = len(pe)
        pe = pe[gs_.isna() | (gs_ == "test")]
        LOG("5b. nguồn ngoài (ext_test): group không thuộc train/val", len(pe), f"bỏ {n0 - len(pe):,}", reset=True)
        pe = pe[~pe.peptide.isin(set(p.peptide))]
        LOG("5c. ext_test: peptide chưa có trong dữ liệu dev/test chính", len(pe))
        pe = pe.dropna(subset=["first_date"]).assign(protein_split="test", is_ext=1)
        p = pd.concat([p, pe], ignore_index=True)
    p["label"], p["neg_type"], p["parent"] = 1, "pos", ""

    # ---------------- 2. decoy ---------------- #
    print("\n== s4.2 Sinh decoy (N1 chỉ lấy trong cùng tập; cùng độ dài với peptide dương) ==")
    rng = np.random.default_rng(SEED)
    by_split = {}
    for s in ("train", "val", "test"):
        pis = [idx_of[a] for a in psplit.index[psplit.split == s] if a in idx_of]
        for k_ in Lhs:
            w = np.clip(np.array([len(seqs[i]) - k_ + 1 for i in pis]), 0, None)
            by_split[(s, k_)] = (pis, np.cumsum(w))
            print(f"   {s}: {len(pis):,} protein, {int(w.sum()):,} cửa sổ {k_}-mer")

    # Lọc ligand lồng nhau (v2): peptide bị cắt cụt một hai đầu của một ligand đã biết (hoặc ngược lại, kéo dài ra) thường cũng
    # là ligand, nên không phải là decoy tốt. Loại decoy là đoạn con của dương dài hơn, hoặc chứa một dương ngắn hơn.
    sub_longer = {k_: set() for k_ in Lhs}
    if NEST:
        for x in global_pos:
            for k_ in Lhs:
                if k_ < len(x):
                    sub_longer[k_].update(x[i:i + k_] for i in range(len(x) - k_ + 1))
        print(f"   lọc ligand lồng nhau: {sum(len(v) for v in sub_longer.values()):,} đoạn con của dương dài hơn")

    def nested(q):
        k_ = len(q)
        if q in sub_longer.get(k_, ()):
            return True
        for m in range(min(Lhs), k_):
            for i in range(k_ - m + 1):
                if q[i:i + m] in global_pos:
                    return True
        return False

    def ok_decoy(q):
        return q not in global_pos and not (NEST and nested(q))

    def draw(pis, cum, Lk, k):
        out, tries = set(), 0
        if not len(pis) or cum[-1] == 0:
            return out
        while len(out) < k and tries < k * 40:
            tries += 1
            j = int(np.searchsorted(cum, rng.random() * cum[-1], side="right"))
            j = min(j, len(pis) - 1)
            s = seqs[pis[j]]
            if len(s) < Lk:
                continue
            i = rng.integers(len(s) - Lk + 1)
            q = s[i:i + Lk]
            if ok_decoy(q):
                out.add(q)
        return out

    def shuffled(pep, k):
        out = set()
        for _ in range(k * 12):
            q = "".join(rng.permutation(list(pep)))
            if q != pep and ok_decoy(q):
                out.add(q)
            if len(out) >= k:
                break
        return out

    rows = []
    for r in p.itertuples():
        sp, Lk = r.protein_split, len(r.peptide)
        pis, cum = by_split[(sp, Lk)]
        for q in draw(pis, cum, Lk, K):
            rows.append((q, r.allele, "N1", r.peptide, sp, r.protein, r.group_id, r.is_ext))
        own = [idx_of[a] for a in str(r.proteins).split(";") if a in idx_of]
        if own:
            ow = np.cumsum(np.clip([len(seqs[i]) - Lk + 1 for i in own], 0, None))
            for q in draw(own, ow, Lk, K):
                rows.append((q, r.allele, "N2", r.peptide, sp, r.protein, r.group_id, r.is_ext))
        for q in shuffled(r.peptide, K):
            rows.append((q, r.allele, "N3", r.peptide, sp, r.protein, r.group_id, r.is_ext))
    dec = pd.DataFrame(rows, columns=["peptide", "allele", "neg_type", "parent",
                                      "protein_split", "protein", "group_id", "is_ext"])
    dec = dec.drop_duplicates(["peptide", "allele", "neg_type"])
    dec["label"] = 0
    print("  ", dec.neg_type.value_counts().to_dict())

    # ---------------- 3. gộp, gán split cho experiments.py ---------------- #
    cols = ["peptide", "allele", "label", "neg_type", "protein_split", "protein", "group_id",
            "parent", "pmids", "n_studies", "first_date", "tier_pos_min", "is_ext"]
    dec["pmids"] = ""            # decoy không có nghiên cứu hay ngày của riêng nó
    dec["n_studies"] = 0
    dec["first_date"] = pd.NaT
    dec["tier_pos_min"] = 0
    full = pd.concat([p[cols], dec[cols]], ignore_index=True)
    LOG("6. tổng dòng (dương + decoy)", len(full), reset=True)

    ah = full.allele.isin(hold)
    dt = pd.to_datetime(full.first_date, errors="coerce")
    par_date = full.parent.map(p.set_index("peptide").first_date.to_dict())
    dt = dt.fillna(pd.to_datetime(par_date, errors="coerce"))
    late = dt > T
    full["split"] = np.where(
        full.is_ext == 1, "ext_test",
        np.where(full.protein_split != "test", "dev",
                 np.where(ah, "allele_holdout", np.where(late, "temporal", "conv_test"))))
    full["length"] = full.peptide.str.len()
    full["fold"] = np.where(full.protein_split == "train", 1,
                            np.where(full.protein_split == "val", 0, -1))
    full = full.drop_duplicates(["peptide", "allele", "neg_type"])
    LOG("7. sau khử trùng cuối", len(full))
    for k_ in Lhs:
        print(f"      {k_}-mer: {int((full.length == k_).sum()):,} dòng, {int(((full.length == k_) & (full.label == 1)).sum()):,} dương")

    # Cùng một chuỗi 9-mer có thể được rút làm decoy ở hai tập khác nhau, khi nó xuất
    # hiện trong cả một protein train lẫn một protein test. Mô hình sẽ thấy chính chuỗi
    # đó lúc huấn luyện rồi gặp lại lúc kiểm tra, nên phải bỏ hẳn.
    span = full.groupby("peptide").protein_split.nunique()
    bad = set(span[span > 1].index)
    if bad:
        bad_pos = full[(full.peptide.isin(bad)) & (full.label == 1)]
        assert bad_pos.empty, (f"{len(bad_pos):,} peptide DƯƠNG nằm ở hai tập — "
                               f"lỗi ở union-find của s2, không được bỏ qua")
        full = full[~full.peptide.isin(bad)]
    LOG("8. bỏ decoy trùng chuỗi giữa hai tập", len(full), f"({len(bad):,} chuỗi)")
    full = full.drop(columns=["is_ext"])
    full.to_csv(f"{D['final']}/dataset.csv.gz", index=False)
    LOG.save(f"{D['final']}/curation_log.csv")

    # ---------------- 4. kiểm tra ---------------- #
    print("\n== s4.3 Kiểm tra ==")
    REP, d = [], full

    def chk(name, ok_, detail=""):
        REP.append(f"[{'OK ' if ok_ else 'LỖI'}] {name} {detail}")
        print(REP[-1])

    chk("cột bắt buộc cho experiments.py",
        {"peptide", "allele", "label", "neg_type", "split", "fold"} <= set(d.columns))
    chk(f"mọi peptide có độ dài thuộc {Lhs} và gồm 20 acid amin chuẩn",
        bool(d.peptide.str.fullmatch(f"[{''.join(sorted(AA))}]+").all()) and bool(d.peptide.str.len().isin(Lhs).all()))
    chk("mỗi decoy cùng độ dài với peptide dương mà nó đối chiếu",
        bool((d[d.label == 0].peptide.str.len() == d[d.label == 0].parent.str.len()).all()))
    chk("allele đều thuộc panel", bool(d.allele.isin(panel).all()))
    chk("nhãn nhất quán (pos=1, mọi decoy=0)", bool(((d.neg_type == "pos") == (d.label == 1)).all()))
    chk("mỗi peptide chỉ nằm ở một protein_split",
        bool((d.groupby("peptide").protein_split.nunique() == 1).all()))
    dev_pep = set(d.loc[d.split == "dev", "peptide"])
    tst_pep = set(d.loc[d.split != "dev", "peptide"])
    chk("không peptide nào vừa ở dev vừa ở một tập test", not (dev_pep & tst_pep))
    # Một peptide CÓ THỂ nằm ở nhiều tập test: nó là ligand của allele này trước T và của
    # allele khác sau T, hoặc của cả allele holdout. Cả ba đều nằm trên protein test và
    # không bao giờ được huấn luyện, nên đây là thông tin, không phải lỗi.
    multi = int((d[d.split != "dev"].groupby("peptide").split.nunique() > 1).sum())
    REP.append(f"   peptide xuất hiện ở nhiều hơn một tập test: {multi:,} "
               f"(bình thường: cùng peptide, khác allele hoặc khác ngày)")
    print(REP[-1])
    for nt in ("N1", "N2", "N3"):
        x = d[d.neg_type == nt]
        chk(f"{nt} không trùng peptide dương đã quan sát ở bất kỳ allele nào",
            len(x) == 0 or not (set(x.peptide) & global_pos), f"({len(x):,} dòng)")

    # N1 phải đến từ protein CÙNG TẬP — điểm mấu chốt của thiết kế
    win = {}
    for s in ("train", "val", "test"):
        win[s] = set()
        for a in psplit.index[psplit.split == s]:
            q = seqs[idx_of[a]] if a in idx_of else ""
            win[s].update(q[i:i + k_] for k_ in Lhs for i in range(len(q) - k_ + 1))
    n1 = d[d.neg_type == "N1"]
    n1s = n1.sample(min(5000, len(n1)), random_state=0) if len(n1) else n1
    chk("N1 (mẫu 5000) nằm trong protein CÙNG TẬP",
        all(q in win[s] for q, s in zip(n1s.peptide, n1s.protein_split)), f"({len(n1):,} dòng)")
    n2 = d[d.neg_type == "N2"]
    n2s = n2.sample(min(3000, len(n2)), random_state=0) if len(n2) else n2
    own = p.set_index("peptide").proteins.to_dict()
    chk("N2 (mẫu 3000) nằm trong CHÍNH protein nguồn của peptide dương",
        all(any(q in seqs[idx_of[a]] for a in str(own.get(par, "")).split(";") if a in idx_of)
            for q, par in zip(n2s.peptide, n2s.parent)))
    chk("allele holdout không xuất hiện ở dev",
        not (set(d.loc[d.split == "dev", "allele"]) & set(hold)))

    if NEST:
        dd_ = d[d.label == 0]
        ds_ = dd_.sample(min(5000, len(dd_)), random_state=1) if len(dd_) else dd_
        chk("decoy (mẫu 5000) không lồng nhau với ligand đã biết", not any(nested(q) for q in ds_.peptide))
    ex_ = d[d.split == "ext_test"]
    if len(ex_):
        chk("ext_test: không peptide nào cũng nằm ở dev", not (set(ex_.peptide) & dev_pep))
        chk("ext_test: chỉ nằm trên protein thuộc tập test (hoặc ngoài pool)", bool((ex_.protein_split == "test").all()))

    # chẩn đoán rò rỉ: k-mer dùng chung giữa protein train và protein test
    shared = win["train"] & win["test"]
    frac = len(shared) / max(1, len(win["test"]))
    REP.append(f"   {Lhs}-mer dùng chung giữa protein train và protein test: "
               f"{len(shared):,} / {len(win['test']):,} ({100*frac:.3f}% của test)")
    print(REP[-1])
    if frac > 0.01:
        REP.append("   CẢNH BÁO: tỉ lệ trùng cao, gom cụm tương đồng có thể chưa đủ chặt.")
        print(REP[-1])

    # ---------------- 5. báo cáo ---------------- #
    print("\nKích thước và chance AUPRC theo tập:")
    for sp in ("dev", "conv_test", "temporal", "allele_holdout", "ext_test"):
        x = d[d.split == sp]
        for sub, lab in (((x.fold == 1), "dev/train"), ((x.fold == 0), "dev/val")) \
                if sp == "dev" else (((x.index == x.index), sp),):
            y = x[sub]
            npos = int((y.label == 1).sum())
            if not npos:
                continue
            line = f"   {lab:<16}"
            for nt in ("N1", "N2", "N3"):
                nn = int((y.neg_type == nt).sum())
                if nn:
                    line += f" | {nt}: {npos:,}+/{nn:,}- chance {npos/(npos+nn):.3f}"
            REP.append(line)
            print(line)
    print("\nDương theo allele x split:")
    print(d[d.label == 1].groupby(["allele", "split"]).size().unstack(fill_value=0).to_string())

    nbad = sum(r.startswith("[LỖI]") for r in REP)
    open(f"{D['final']}/validation_report.txt", "w", encoding="utf-8").write(
        "\n".join(REP) + f"\n\nSố kiểm tra lỗi: {nbad}\n")
    mark_done(f"{D['final']}/s4.done.json", n_rows=int(len(d)),
              n_pos=int((d.label == 1).sum()), errors=nbad, neg_ratio=K)
    print(f"\nSố kiểm tra lỗi: {nbad}. Đã lưu {D['final']}/dataset.csv.gz")
    return d


if __name__ == "__main__":
    run(make_cfg())
