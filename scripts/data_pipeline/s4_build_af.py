# -*- coding: utf-8 -*-
"""
s4_build_af.py — (v3, ALLELE-FREE) sinh decoy, thêm flank, dựng dataset cuối, kiểm tra rò rỉ.

Khác s4_build (v2):
  * mức PEPTIDE, không có allele (cột `allele` = "ANY" để tương thích mã đọc dataset);
  * decoy CÙNG ĐỘ DÀI với peptide dương và có flank 5 acid amin hai đầu lấy từ chính cửa sổ proteome của nó, giống cách s2 lấy
    flank của peptide dương. Nếu decoy không có flank thì mô hình phân biệt bằng việc có / không có flank (rò rỉ). Decoy N3
    (xáo trộn) giữ flank của peptide dương gốc;
  * tỉ lệ decoy theo tập: dev/train dùng NEG_RATIO_TRAIN (rẻ), val và test dùng NEG_RATIO_EVAL (khớp BigMHC, khoảng 1:20 mỗi loại);
  * nguồn ngoài chỉ để kiểm tra (`ext_test`) chỉ cần cột peptide (mọi dự án miễn dịch peptide HLA-I, không cần đơn allele):
    giữ peptide KHÔNG có trong IEDB người, nằm trên protein thuộc test hoặc ngoài pool, chưa xuất hiện ở dev.

Ra (datasets/final{VERSION}/): dataset.csv.gz, validation_report.txt, curation_log.csv, s4af.done.json
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd

from config import AA, H, Log, dirs, is_done, make_cfg, mark_done, read_fasta

FL = 5   # độ dài flank, khớp s2


def run(cfg: dict) -> pd.DataFrame:
    D = dirs(cfg)
    assert is_done(f"{D['final']}/s3af.done.json"), "Chưa chạy s3_select_af"
    sel = json.load(open(f"{D['final']}/selection_af.json"))
    prov = json.load(open(f"{D['interim_src']}/provenance.json"))
    Lhs, SEED = list(sel["lengths"]), sel["seed"]
    KT, KE = int(cfg["NEG_RATIO_TRAIN"]), int(cfg["NEG_RATIO_EVAL"])
    convention = cfg.get("AF_DECOY_CONVENTION", "legacy")
    if convention not in ("legacy", "same-source-n1"):
        raise ValueError(f"Unknown AF_DECOY_CONVENTION: {convention}")
    canonical = convention == "same-source-n1"
    NEST = bool(cfg.get("NESTED_FILTER", True))
    LOG = Log()

    pos = pd.read_csv(f"{D['final']}/positives_af.csv.gz", dtype={"pmids": str, "n_flank": str, "c_flank": str, "late": bool},
                      parse_dates=["first_date"], keep_default_na=False, na_values=[""])
    pos[["n_flank", "c_flank"]] = pos[["n_flank", "c_flank"]].fillna("")
    psplit = pd.read_csv(f"{D['final']}/protein_split.csv").set_index("protein")
    pf = prov["proteome_file"]
    if not os.path.exists(pf):                       # provenance ghi đường dẫn Colab; chạy ở máy khác thì lấy cùng tên trong datasets/raw
        pf = f"{D['raw']}/{os.path.basename(pf)}"
    ids, seqs = read_fasta(pf)
    idx_of = {a: i for i, a in enumerate(ids)}
    T = pd.Timestamp(sel["T"])

    agg = pd.read_csv(f"{D['interim_src']}/ligands_all.csv.gz", usecols=["peptide", "n_pos", "allele"])
    global_pos = set(agg.loc[agg.n_pos > 0, "peptide"])               # mọi peptide từng là dương ở bất kỳ allele (kể cả không phải người)
    human_pos = set(agg.loc[(agg.n_pos > 0) & agg.allele.astype(str).str.startswith("HLA"), "peptide"])
    print(f"Peptide dương đã quan sát (mọi allele, mọi độ dài): {len(global_pos):,}; người: {len(human_pos):,}")
    pos["is_ext"] = 0
    pos["ext_known"] = False
    LOG("1. peptide dương IEDB người, có protein và split", len(pos), reset=True)

    # ---------------- ext_test: nguồn ngoài chỉ có cột peptide ---------------- #
    ext_src = cfg.get("AF_EXTERNAL") or []
    if ext_src:
        gsplit = {int(g): v for g, v in json.load(open(f"{D['final']}/splits_af.json")).items()}
        want = {}
        for s in ext_src:
            e = pd.read_csv(f"{D['raw']}/{s['path']}", dtype=str)
            col = s.get("peptide", "peptide")
            pep = e[col].str.strip().str.upper()
            pep = pep[pep.str.len().isin(Lhs) & pep.map(lambda x: isinstance(x, str) and set(x) <= AA)].drop_duplicates()
            print(f"   {s['name']}: {len(e):,} dòng -> {len(pep):,} peptide hợp lệ")
            for p in pep:
                want.setdefault(p, []).append(s["name"])
        n_all = len(want)
        n_known = sum(p in human_pos for p in want)
        if not cfg.get("AF_EXT_KEEP_KNOWN", True):
            want = {p: v for p, v in want.items() if p not in human_pos}
        LOG("5a. ext_test: peptide của nguồn ngoài", len(want),
            f"{n_known:,}/{n_all:,} đã có trong IEDB người" + ("" if cfg.get("AF_EXT_KEEP_KNOWN", True) else ", đã bỏ"))
        by_len = {k: {p for p in want if len(p) == k} for k in Lhs}
        hit = {}
        for pi, s in enumerate(seqs):
            n = len(s)
            for k, S in by_len.items():
                if not S or n < k:
                    continue
                for i in range(n - k + 1):
                    w = s[i:i + k]
                    if w in S and w not in hit:
                        hit[w] = (pi, i)
        src_date = {x["name"]: (pd.Timestamp(x["date"]) if x.get("date") else pd.NaT) for x in ext_src}
        rows = []
        for p, (pi, i) in hit.items():
            s = seqs[pi]
            rows.append(dict(peptide=p, length=len(p), protein=ids[pi], proteins=ids[pi], n_flank=s[max(0, i - FL):i],
                             c_flank=s[i + len(p):i + len(p) + FL], pmids=";".join(sorted(set(want[p]))),
                             first_date=src_date[want[p][0]]))
        pe = pd.DataFrame(rows)
        LOG("5b. ext_test: tìm thấy trong proteome", len(pe))
        # group: lấy từ protein_map nếu có, nếu không coi là ngoài pool; chỉ loại khi protein thuộc train/val
        pmp = pd.read_csv(f"{D['interim_src']}/protein_map.csv.gz", usecols=["protein", "group_id"]).drop_duplicates("protein")
        pe = pe.merge(pmp, on="protein", how="left")
        gs_ = pe.group_id.map(lambda g: gsplit.get(int(g)) if pd.notna(g) else None)
        ps_ = pe.protein.map(psplit.split)
        ok = ~((gs_.isin(["train", "val"])) | (ps_.isin(["train", "val"])))
        pe = pe[ok]
        LOG("5c. ext_test: protein không thuộc train/val", len(pe))
        pe = pe[~pe.peptide.isin(set(pos.peptide))]
        LOG("5d. ext_test: peptide chưa có trong dev/test chính", len(pe))
        known = pe.peptide.isin(human_pos)
        cap = int(cfg.get("AF_EXT_KNOWN_MAX", 20000))
        if known.sum() > cap:                          # peptide đã có trong IEDB (ext_known) rất nhiều: lấy mẫu ngẫu nhiên cố định theo seed
            keep_known = pe[known].sample(cap, random_state=SEED)
            pe = pd.concat([pe[~known], keep_known], ignore_index=True)
        LOG("5e. ext_test: sau khi giới hạn phần đã có trong IEDB", len(pe),
            f"mới {int((~pe.peptide.isin(human_pos)).sum()):,}, đã có {int(pe.peptide.isin(human_pos).sum()):,} (trần {cap:,})")
        pe = pe.assign(protein_split="test", split="ext_test", fold=-1, n_studies=1, tier_pos_min=1, resolved=False, n_records=1,
                       late=False, is_ext=1, ext_known=pe.peptide.isin(human_pos), group_id=pe.group_id.fillna(-1).astype(int))
        pos = pd.concat([pos, pe[[c for c in pos.columns if c in pe.columns]]], ignore_index=True)
        pos[["n_flank", "c_flank"]] = pos[["n_flank", "c_flank"]].fillna("")

    global_pos |= set(pos.peptide)          # kể cả peptide ext_test (không có trong IEDB): decoy không được trùng chúng

    # ---------------- decoy ---------------- #
    print("\n== s4af.2 Sinh decoy (cùng độ dài, có flank; N1 chỉ lấy trong cùng tập) ==")
    rng = np.random.default_rng(SEED)
    by_split = {}
    for s in ("train", "val", "test"):
        pis = [idx_of[a] for a in psplit.index[psplit.split == s] if a in idx_of]
        for k_ in Lhs:
            w = np.clip(np.array([len(seqs[i]) - k_ + 1 for i in pis]), 0, None)
            by_split[(s, k_)] = (pis, np.cumsum(w))
        print(f"   {s}: {len(pis):,} protein")
    # N1 của val và test: pool protein rộng hơn. Protein giàu ligand có ít cửa sổ không phải ligand (khoảng 500 cửa sổ mỗi độ dài,
    # trong khi cần 20 decoy cho mỗi dương, tức hơn 400), nên chỉ lấy trong 800 protein test thì N1 cạn và tỉ lệ thực chỉ khoảng 1:12.
    # Mở rộng bằng các protein KHÔNG thuộc train/val/test (chưa có trong pool); chia đôi theo băm để val và test không dùng chung.
    # Train giữ nguyên pool riêng, nên decoy của val/test không bao giờ nằm trong protein train.
    if cfg.get("AF_EXTRA_DECOY_POOL", True):
        used = set(psplit.index)
        extra = {"val": [], "test": []}
        for i, a_ in enumerate(ids):
            if a_ not in used:
                extra["val" if H(SEED, f"decoypool|{a_}") % 2 == 0 else "test"].append(i)
        for s in ("val", "test"):
            for k_ in Lhs:
                pis = by_split[(s, k_)][0] + extra[s]
                w = np.clip(np.array([len(seqs[i]) - k_ + 1 for i in pis]), 0, None)
                by_split[(s, k_)] = (pis, np.cumsum(w))
        print(f"   pool decoy N1 mở rộng: val +{len(extra['val']):,} protein, test +{len(extra['test']):,} protein")
    sub_longer = {k_: set() for k_ in Lhs}
    if NEST:
        for x in global_pos:
            for k_ in Lhs:
                if k_ < len(x):
                    sub_longer[k_].update(x[i:i + k_] for i in range(len(x) - k_ + 1))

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

    def draw(pis, cum, Lk, k, exclude_proteins=()):
        """k cửa sổ ngẫu nhiên: [(peptide, n_flank, c_flank, protein_id)]."""
        out, seen, tries = [], set(), 0
        if not len(pis) or cum[-1] == 0:
            return out
        while len(out) < k and tries < k * 40:
            tries += 1
            j = min(int(np.searchsorted(cum, rng.random() * cum[-1], side="right")), len(pis) - 1)
            s = seqs[pis[j]]
            if len(s) < Lk or ids[pis[j]] in exclude_proteins:
                continue
            i = int(rng.integers(len(s) - Lk + 1))
            q = s[i:i + Lk]
            if q in seen or not ok_decoy(q):
                continue
            seen.add(q)
            out.append((q, s[max(0, i - FL):i], s[i + Lk:i + Lk + FL], ids[pis[j]]))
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
    for r in pos.itertuples():
        sp, Lk = r.protein_split, len(r.peptide)
        K = KT if sp == "train" else KE
        pis, cum = by_split[(sp, Lk)]
        source_ids = set(str(r.proteins).split(";"))
        for q, nf, cf, pr in draw(pis, cum, Lk, K, source_ids if canonical else ()):
            rows.append((q, "N2" if canonical else "N1", r.peptide, sp, pr, r.group_id, nf, cf, r.is_ext))
        own = [idx_of[a] for a in ([r.protein] if canonical else str(r.proteins).split(";")) if a in idx_of]
        if own:
            ow = np.cumsum(np.clip([len(seqs[i]) - Lk + 1 for i in own], 0, None))
            for q, nf, cf, pr in draw(own, ow, Lk, K):
                rows.append((q, "N1" if canonical else "N2", r.peptide, sp, pr, r.group_id, nf, cf, r.is_ext))
        for q in sorted(shuffled(r.peptide, K)):
            nf, cf = ("", "") if canonical else (r.n_flank, r.c_flank)
            rows.append((q, "N3", r.peptide, sp, r.protein, r.group_id, nf, cf, r.is_ext))
    dec = pd.DataFrame(rows, columns=["peptide", "neg_type", "parent", "protein_split", "protein", "group_id",
                                      "n_flank", "c_flank", "is_ext"])
    dec = dec.drop_duplicates(["peptide", "neg_type"])
    print("  ", dec.neg_type.value_counts().to_dict())

    # ---------------- gộp ---------------- #
    pos["label"], pos["neg_type"], pos["parent"] = 1, "pos", ""
    dec["label"] = 0
    dec["pmids"], dec["n_studies"], dec["first_date"], dec["tier_pos_min"], dec["resolved"] = "", 0, pd.NaT, 0, False
    dec["n_records"] = 0
    dec["late"], dec["ext_known"] = False, False          # gán lại từ peptide dương đối chiếu bên dưới
    cols = ["peptide", "label", "neg_type", "protein_split", "protein", "group_id", "parent", "pmids", "n_studies",
            "first_date", "tier_pos_min", "resolved", "n_flank", "c_flank", "is_ext", "late", "ext_known"]
    full = pd.concat([pos[cols + ["split", "fold"]], dec[cols]], ignore_index=True)
    full = full.reset_index(drop=True)
    LOG("6. tổng dòng (dương + decoy)", len(full), reset=True)
    # split của decoy = split của peptide dương mà nó đối chiếu
    sp_of = pos.drop_duplicates("peptide").set_index("peptide")[["split", "fold"]]
    d_idx = full.label == 0
    par = full.loc[d_idx, "parent"].map(sp_of.split)
    full.loc[d_idx, "split"] = par.values
    full.loc[d_idx, "fold"] = full.loc[d_idx, "parent"].map(sp_of.fold).values
    late_of = pos.drop_duplicates("peptide").set_index("peptide").late
    full.loc[d_idx, "late"] = full.loc[d_idx, "parent"].map(late_of).values
    full["late"] = full.late.fillna(False).astype(bool)
    known_of = pos.drop_duplicates("peptide").set_index("peptide").ext_known
    full.loc[d_idx, "ext_known"] = full.loc[d_idx, "parent"].map(known_of).values
    full["ext_known"] = full.ext_known.fillna(False).astype(bool)
    full["fold"] = full.fold.astype("int8")
    full = full.drop_duplicates(["peptide", "neg_type"])
    LOG("7. sau khử trùng", len(full))
    span = full.groupby("peptide").protein_split.nunique()
    bad = set(span[span > 1].index)
    if bad:
        assert full[(full.peptide.isin(bad)) & (full.label == 1)].empty, "peptide DƯƠNG nằm ở hai tập: lỗi group"
        full = full[~full.peptide.isin(bad)]
    LOG("8. bỏ decoy trùng chuỗi giữa hai tập", len(full), f"({len(bad):,} chuỗi)")
    full["allele"] = "ANY"
    full["length"] = full.peptide.str.len()
    full["pride_projects"] = full.pmids.where(full.is_ext.eq(1) & full.label.eq(1), "")
    full["decoy_convention"] = convention
    full = full.drop(columns=["is_ext"])
    full.to_csv(f"{D['final']}/dataset.csv.gz", index=False)
    LOG.save(f"{D['final']}/curation_log.csv")

    # ---------------- kiểm tra ---------------- #
    print("\n== s4af.3 Kiểm tra ==")
    REP, d = [], full

    def chk(name, ok_, detail=""):
        REP.append(f"[{'OK ' if ok_ else 'LỖI'}] {name} {detail}")
        print(REP[-1])

    chk("cột bắt buộc", {"peptide", "allele", "label", "neg_type", "split", "fold", "n_flank", "c_flank"} <= set(d.columns))
    chk(f"mọi peptide có độ dài thuộc {Lhs}, 20 acid amin chuẩn",
        bool(d.peptide.str.fullmatch(f"[{''.join(sorted(AA))}]+").all()) and bool(d.length.isin(Lhs).all()))
    chk("decoy cùng độ dài với peptide dương đối chiếu", bool((d[d.label == 0].length == d[d.label == 0].parent.str.len()).all()))
    chk("nhãn nhất quán", bool(((d.neg_type == "pos") == (d.label == 1)).all()))
    chk("mỗi peptide chỉ ở một protein_split", bool((d.groupby("peptide").protein_split.nunique() == 1).all()))
    dev_pep = set(d.loc[d.split == "dev", "peptide"])
    tst_pep = set(d.loc[d.split != "dev", "peptide"])
    chk("không peptide nào vừa ở dev vừa ở test", not (dev_pep & tst_pep))
    for nt in ("N1", "N2", "N3"):
        x = d[d.neg_type == nt]
        chk(f"{nt} không trùng peptide dương đã quan sát", len(x) == 0 or not (set(x.peptide) & global_pos), f"({len(x):,} dòng)")
    if NEST:
        dd_ = d[d.label == 0]
        ds_ = dd_.sample(min(5000, len(dd_)), random_state=1)
        chk("decoy (mẫu 5000) không lồng nhau với ligand đã biết", not any(nested(q) for q in ds_.peptide))
    fl = d[d.neg_type != "N3"].groupby("label").apply(lambda g: float(((g.n_flank.str.len() == FL) & (g.c_flank.str.len() == FL)).mean()),
                                  include_groups=False)
    chk("tỉ lệ có đủ flank 2 đầu của dương và decoy lệch không quá 3 điểm %", abs(fl.get(1, 0) - fl.get(0, 0)) < 0.03,
        f"(dương {fl.get(1, 0):.3f}, decoy {fl.get(0, 0):.3f})")
    ex_ = d[d.split == "ext_test"]
    if len(ex_):
        chk("ext_test (phần mới, ext_known = False): không peptide nào có trong IEDB người",
            not (set(ex_[(ex_.label == 1) & ~ex_.ext_known].peptide) & human_pos))
        chk("ext_test: không peptide nào ở dev", not (set(ex_.peptide) & dev_pep))
    print("\nKích thước và chance AUPRC theo tập:")
    for sp in ("dev", "test", "ext_test"):
        x = d[d.split == sp]
        parts = [((x.fold == 1), "dev/train"), ((x.fold == 0), "dev/val")] if sp == "dev" else [((x.index == x.index), sp)]
        if sp == "test":
            parts += [(~x.late, "test_pre"), (x.late, "test_post")]
        if sp == "ext_test":
            parts += [(~x.ext_known, "ext_novel"), (x.ext_known, "ext_known")]
        for sub, lab in parts:
            y = x[sub]
            npos = int((y.label == 1).sum())
            if not npos:
                continue
            line = f"   {lab:<10}"
            for nt in ("N1", "N2", "N3"):
                nn = int((y.neg_type == nt).sum())
                if nn:
                    line += f" | {nt}: {npos:,}+/{nn:,}- chance {npos / (npos + nn):.3f}"
            REP.append(line)
            print(line)
    REP.append("   decoy mỗi dương theo tập (mục tiêu: train " + str(KT) + ", val/test/ext " + str(KE) + "):")
    for sp in ("dev", "test", "ext_test"):
        x = d[d.split == sp]
        if x.label.sum():
            REP.append(f"   {sp:<10} " + " ".join(f"{nt}: {int((x.neg_type == nt).sum()) / int(x.label.sum()):.1f}" for nt in ("N1", "N2", "N3")))
            print(REP[-1])
    nbad = sum(r.startswith("[LỖI]") for r in REP)
    open(f"{D['final']}/validation_report.txt", "w", encoding="utf-8").write("\n".join(REP) + f"\n\nSố kiểm tra lỗi: {nbad}\n")
    mark_done(f"{D['final']}/s4af.done.json", n_rows=int(len(d)), n_pos=int((d.label == 1).sum()), errors=nbad,
              neg_ratio_train=KT, neg_ratio_eval=KE, decoy_convention=convention)
    print(f"\nSố kiểm tra lỗi: {nbad}. Đã lưu {D['final']}/dataset.csv.gz")
    return d


if __name__ == "__main__":
    run(make_cfg())
