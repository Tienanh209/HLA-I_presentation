# -*- coding: utf-8 -*-
"""
s3_select_af.py — (v3, ALLELE-FREE) chọn peptide dương mức PEPTIDE và chia train/val/test theo cụm protein.

Bài toán v3: peptide có được trình diện bởi HLA-I người không (không biết allele). Nhãn dương = peptide được rửa ra từ HLA-I
người, kể cả bản ghi 'HLA class I' chưa gán allele (v2 bỏ các bản ghi này). Vì vậy KHÔNG có panel allele, allele holdout, LOAO.

Đọc thẳng đầu ra của s1/s2 ở datasets/interim (interim_src): protein_map đã có đủ peptide dương của mọi allele nên không
cần s1b hay s2. Quy trình:
  1. gộp bản ghi (peptide, allele) người thành MỘT dòng cho mỗi peptide (ngày sớm nhất, hợp PMID, cờ `resolved` = có ít nhất
     một bản ghi allele 4 chữ số);
  2. gắn protein nguồn, group_id, và 5 acid amin flank hai đầu từ protein_map (bỏ peptide 'lang thang' và không khớp proteome);
  3. chia group theo cụm protein thành train / val / test (cùng cách s3_select);
  4. protein test là MỘT tập `test`; cột `late` = first_date > T (báo cáo peptide cũ / mới riêng); dòng của train/val chỉ giữ first_date <= T.

Ra (datasets/final{VERSION}/): positives_af.csv.gz, selection_af.json, splits_af.json, protein_split.csv, s3af.done.json
"""
from __future__ import annotations

import json

import pandas as pd

from config import H, dirs, is_done, make_cfg, mark_done


def positives_peptide_level(agg: pd.DataFrame, lengths, max_tier: int) -> pd.DataFrame:
    """Mỗi peptide người có dương: một dòng."""
    h = agg[agg.allele.astype(str).str.startswith("HLA") & (agg.n_pos > 0) & agg.length.isin(lengths)
            & (agg.tier_pos_min <= max_tier)]
    h = h.assign(res=(h.allele_resolution == "four_digit"))
    g = h.groupby("peptide")
    out = g.agg(length=("length", "first"), first_date=("first_date", "min"), tier_pos_min=("tier_pos_min", "min"),
                resolved=("res", "max"), n_records=("allele", "size")).reset_index()
    pm = g.pmids.agg(lambda s: ";".join(sorted({p for x in s.dropna() for p in str(x).split(";") if p})))
    out = out.merge(pm.rename("pmids").reset_index(), on="peptide")
    out["n_studies"] = out.pmids.map(lambda s: 0 if not s else s.count(";") + 1)
    return out


def run(cfg: dict) -> dict:
    D = dirs(cfg)
    src = D["interim_src"]
    assert is_done(f"{src}/s2.done.json"), f"Chưa chạy s2_proteins ở {src}"
    SEED, Lhs = cfg["SEED"], list(cfg["LENGTHS"])
    agg = pd.read_csv(f"{src}/ligands_all.csv.gz", dtype={"pmids": str}, parse_dates=["first_date"])
    if "ext_test" in agg:
        agg = agg[agg.ext_test == 0]
    pmap = pd.read_csv(f"{src}/protein_map.csv.gz")
    prov = json.load(open(f"{src}/provenance.json"))
    d_dl = pd.Timestamp(prov["download_date"])

    # ---------------- 1. peptide dương ---------------- #
    pos = positives_peptide_level(agg, Lhs, cfg["AF_MAX_POS_TIER"])
    print(f"Peptide dương người duy nhất, độ dài {Lhs}, tier <= {cfg['AF_MAX_POS_TIER']}: {len(pos):,} "
          f"(có allele 4 chữ số ở >= 1 bản ghi: {int(pos.resolved.sum()):,}; chỉ 'HLA class I' hoặc serotype: {int((~pos.resolved).sum()):,})")
    pm = pmap[pmap.length.isin(Lhs) & (pmap.get("promiscuous", 0) == 0)][
        ["peptide", "protein", "proteins", "group_id", "n_flank", "c_flank"]]
    n_pro = int(pmap.length.isin(Lhs).sum()) - len(pm)
    pos = pos.merge(pm, on="peptide", how="inner")
    print(f"   khớp được proteome (không 'lang thang'): {len(pos):,}; loại {n_pro:,} peptide lang thang")
    pos[["n_flank", "c_flank"]] = pos[["n_flank", "c_flank"]].fillna("")
    pos = pos.dropna(subset=["first_date"])
    T = pd.Timestamp(cfg["T"]) if cfg["T"] else d_dl - pd.DateOffset(months=24)
    E = pd.Timestamp(cfg["E"]) if cfg["E"] else d_dl - pd.DateOffset(months=6)
    assert T < E and E <= d_dl - pd.Timedelta(days=180), "T < E và E cách ngày tải >= 6 tháng"
    pos = pos[pos.first_date <= E]
    print(f"   có ngày và công bố trước E = {E.date()}: {len(pos):,}; sau T = {T.date()}: {int((pos.first_date > T).sum()):,}")

    # ---------------- 2. pool protein ---------------- #
    per_prot = pos.groupby("protein").agg(n_pos=("peptide", "size"), group_id=("group_id", "first"))
    targets = [("train", cfg["AF_N_TRAIN_PROTEINS"]), ("val", cfg["AF_N_VAL_PROTEINS"]), ("test", cfg["AF_N_TEST_PROTEINS"])]
    need = sum(t for _, t in targets)
    print(f"\n[6.2] Ngưỡng MIN_LIGANDS_PER_PROTEIN (cần tối thiểu {need:,} protein):")
    for thr in (1, 5, 10, 20, 50):
        s = per_prot[per_prot.n_pos >= thr]
        print(f"   >= {thr:>3}: {len(s):>7,} protein | {int(s.n_pos.sum()):>9,} dương | {s.group_id.nunique():>6,} group"
              + ("" if len(s) >= need else "  <-- KHÔNG ĐỦ"))
    thr = cfg["MIN_LIGANDS_PER_PROTEIN"]
    pool = per_prot[per_prot.n_pos >= thr]
    assert len(pool) >= need, f"Pool chỉ có {len(pool):,} protein ở ngưỡng {thr}, cần {need:,}."
    cap_g = max(1, int(cfg["MAX_GROUP_FRAC"] * min(t for _, t in targets)))
    gall = pool.groupby("group_id").size()
    big = gall[gall > cap_g]
    if len(big):
        lost = int(pool.loc[pool.group_id.isin(big.index), "n_pos"].sum())
        print(f"   bỏ qua {len(big):,} group lớn hơn {cap_g} protein: {int(big.sum()):,} protein, {lost:,} dương "
              f"(group lớn nhất {int(big.max()):,} protein)")
        pool = pool[~pool.group_id.isin(big.index)]
    assert len(pool) >= need, f"Sau khi bỏ group lớn, pool còn {len(pool):,} protein, cần {need:,}."
    gsize = pool.groupby("group_id").size().sort_values(ascending=False)
    order = sorted(gsize.index, key=lambda g: H(SEED, f"group|{g}"))
    assign, got, gi = {}, {k: 0 for k, _ in targets}, 0
    for name, tgt in targets:
        while got[name] < tgt and gi < len(order):
            g = order[gi]; gi += 1
            assign[g] = name
            got[name] += int(gsize[g])
    print(f"\nChia theo group (seed {SEED}): " + " | ".join(f"{k} {got[k]:,}/{t:,} protein" for k, t in targets)
          + f" | còn {len(order) - gi:,} group chưa dùng")
    prot_split = pool.assign(split=pool.group_id.map(assign)).dropna(subset=["split"])
    prot_split.reset_index().to_csv(f"{D['final']}/protein_split.csv", index=False)

    # ---------------- 3. gán split cho peptide dương ---------------- #
    q = pos.assign(protein_split=pos.protein.map(prot_split.split)).dropna(subset=["protein_split"]).copy()
    late = q.first_date > T
    q = q[(q.protein_split == "test") | ~late]                      # train/val chỉ giữ dữ liệu trước T
    q["split"] = "dev"
    q.loc[q.protein_split == "test", "split"] = "test"
    q["late"] = late.reindex(q.index)
    q["fold"] = q.protein_split.map({"train": 1, "val": 0, "test": -1})
    cols = ["peptide", "length", "protein", "proteins", "group_id", "protein_split", "split", "fold", "pmids", "n_studies",
            "first_date", "tier_pos_min", "resolved", "n_records", "n_flank", "c_flank", "late"]
    q[cols].to_csv(f"{D['final']}/positives_af.csv.gz", index=False)

    rep = q.groupby(["split", "length"]).size().unstack(fill_value=0)
    print("\nPeptide dương theo tập x độ dài:")
    print(rep.to_string())
    print("\nPeptide dương theo tập x đã gán allele:")
    print(q.groupby(["split", "resolved"]).size().unstack(fill_value=0).to_string())
    print("\nPeptide dương của tập test, cũ / mới (late = sau T):", q[q.split == "test"].late.value_counts().to_dict())
    if int(((q.split == "test") & q.late).sum()) < 1000:
        print("   CẢNH BÁO: phần test mới (late) dưới 1000 peptide dương.")

    sel = dict(lengths=Lhs, T=str(T.date()), E=str(E.date()), seed=SEED, download_date=str(d_dl.date()),
               max_pos_tier=cfg["AF_MAX_POS_TIER"], min_ligands_per_protein=thr, max_group_proteins=cap_g,
               n_proteins={k: int(got[k]) for k, _ in targets}, targets={k: int(t) for k, t in targets},
               n_positives={k: int(v) for k, v in q.groupby("split").size().items()})
    json.dump(sel, open(f"{D['final']}/selection_af.json", "w"), indent=1)
    json.dump({str(g): s for g, s in assign.items()}, open(f"{D['final']}/splits_af.json", "w"), indent=1)
    mark_done(f"{D['final']}/s3af.done.json", n_pos=int(len(q)), **{k: int(got[k]) for k, _ in targets})
    print("\ns3_af xong. Chạy tiếp s4_build_af.")
    return sel


if __name__ == "__main__":
    run(make_cfg())
