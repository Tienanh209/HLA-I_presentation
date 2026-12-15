# -*- coding: utf-8 -*-
"""
s3_select.py — chọn panel allele, chọn pool protein, chia train/val/test THEO CỤM.

Bước nhẹ: chạy lại thoải mái khi đổi panel, ngưỡng hay số protein.
In sẵn ba bảng mà kế hoạch nói phải đo trước khi chốt (mục 6 của phase2 plan):
  6.1 panel allele có giữ được 15 allele không
  6.2 ngưỡng MIN_LIGANDS_PER_PROTEIN
  6.3 kích thước test_temporal và test_unseen_allele

Đơn vị chia tập là `group_id` của s2 (đã gộp protein dùng chung peptide và
protein tương đồng), KHÔNG phải từng protein.

Ra (trong datasets/final/):
  selection.json, splits.json, allele_selection.csv, protein_split.csv
"""
from __future__ import annotations

import json

import pandas as pd

from config import H, dirs, is_done, make_cfg, mark_done


def load(cfg):
    D = dirs(cfg)
    assert is_done(f"{D['interim']}/s2.done.json"), "Chưa chạy s2_proteins"
    agg = pd.read_csv(f"{D['interim']}/ligands_all.csv.gz", dtype={"pmids": str},
                      parse_dates=["first_date"])
    pmap = pd.read_csv(f"{D['interim']}/protein_map.csv.gz")
    prov = json.load(open(f"{D['interim']}/provenance.json"))
    return D, agg, pmap, prov


def run(cfg: dict) -> dict:
    D, agg, pmap, prov = load(cfg)
    Lhs, SEED = list(cfg["LENGTHS"]), cfg["SEED"]
    if "ext_test" in agg:                       # nguồn ngoài chỉ để kiểm tra (s1b): không tham gia chọn panel / pool
        agg = agg[agg.ext_test == 0]
    d_dl = pd.Timestamp(prov["download_date"])

    # ---------------- 1. lọc phần dương dùng được ---------------- #
    p = agg[agg.length.isin(Lhs) & (agg.n_pos > 0) & (agg.conflict == 0)
            & (agg.tier_pos_min <= cfg["MAX_POS_TIER"])]
    print(f"Độ dài {Lhs}, tier dương <= {cfg['MAX_POS_TIER']}, bỏ cặp xung đột: "
          f"{len(p):,} cặp, {p.allele.nunique():,} allele")
    print("   theo độ phân giải allele:", p.groupby("allele_resolution").size().to_dict())
    p = p[(p.allele_resolution == "four_digit") & (p.human_hla == 1)]
    pm = pmap[pmap.length.isin(Lhs) & (pmap.get("promiscuous", 0) == 0)][
        ["peptide", "protein", "proteins", "n_proteins", "group_id"]]
    n_pro = int(pmap.length.isin(Lhs).sum()) - len(pm)
    if n_pro:
        print(f"   loại {n_pro:,} peptide 'lang thang' (khớp quá nhiều protein)")
    n_before = len(p)
    p = p.merge(pm, on="peptide", how="inner")
    print(f"   allele 4 chữ số và có protein nguồn: {len(p):,} cặp "
          f"(mất {n_before - len(p):,} cặp không khớp được proteome)")

    # ---------------- 2. panel allele (bảng 6.1) ---------------- #
    ex = p[["allele", "pmids"]].assign(pmid=p.pmids.fillna("").str.split(";")).explode("pmid")
    ex = ex[ex.pmid != ""]
    cnt = ex.groupby(["allele", "pmid"]).size()
    ac = p.groupby("allele").size().rename("n_pos").to_frame().sort_values("n_pos", ascending=False)
    ac["n_studies"] = cnt.groupby("allele").size().reindex(ac.index).fillna(0).astype(int)
    ac["top_study_share"] = (cnt.groupby("allele").max() / ac.n_pos).reindex(ac.index).round(3)
    ac["n_proteins"] = p.groupby("allele").protein.nunique().reindex(ac.index).fillna(0).astype(int)
    for L_ in Lhs:                                   # số dương theo độ dài (để thấy allele nào thiếu 8-mer / 11-mer)
        ac[f"n_pos_{L_}"] = p[p.length == L_].groupby("allele").size().reindex(ac.index).fillna(0).astype(int)
    # Bảng khảo sát (chỉ đếm, không dùng kết quả mô hình): số allele đủ điều kiện theo từng tổ hợp ngưỡng.
    # Đọc bảng này rồi chốt MIN_POS_PER_ALLELE / MIN_STUDIES / MAX_TOP_STUDY_SHARE trong config, chạy lại s3.
    print("\n[6.0] Số allele đủ điều kiện (n_pos >= hàng, n_studies >= 3 | top_study_share <= cột):")
    for ms in (2, 3, 5):
        tab0 = {}
        for sh in (0.8, 0.9, 1.0):
            tab0[f"share<={sh}"] = {thr: int(((ac.n_pos >= thr) & (ac.n_studies >= ms) & (ac.top_study_share <= sh)).sum())
                                    for thr in (100, 200, 300, 500, 1000)}
        print(f"   n_studies >= {ms}:")
        print("      " + pd.DataFrame(tab0).rename_axis("n_pos >=").to_string().replace("\n", "\n      "))
    ac["eligible"] = (ac.n_pos >= cfg["MIN_POS_PER_ALLELE"]) & (ac.n_studies >= cfg["MIN_STUDIES"])
    if cfg.get("MAX_TOP_STUDY_SHARE"):
        drop = ac.eligible & (ac.top_study_share > cfg["MAX_TOP_STUDY_SHARE"])
        if drop.any():
            print(f"   loại {int(drop.sum())} allele vì một nghiên cứu chiếm quá "
                  f"{cfg['MAX_TOP_STUDY_SHARE']:.0%} số dương: "
                  f"{ac.index[drop].tolist()}")
        ac["eligible"] &= ~drop

    if cfg["ALLELES"]:
        cand = [a for a in cfg["ALLELES"] if a in ac.index and ac.loc[a, "eligible"]]
        panel = sorted(cand, key=lambda a: -ac.loc[a, "n_pos"])[:cfg["TOP_K_ALLELES"]]
        lost = {a: (int(ac.loc[a, "n_pos"]) if a in ac.index else 0)
                for a in cfg["ALLELES"] if a not in cand}
        if lost:
            print("CẢNH BÁO: allele chỉ định tay bị loại (thiếu dữ liệu / ít nghiên cứu):", lost)
    else:
        panel = ac.index[ac.eligible][:cfg["TOP_K_ALLELES"]].tolist()
    ac["in_panel"] = ac.index.isin(panel)
    ac.to_csv(f"{D['final']}/allele_selection.csv")
    print(f"\n[6.1] {len(ac)} allele 4 chữ số; đủ điều kiện {int(ac.eligible.sum())}; "
          f"panel = {len(panel)} (mong muốn {cfg['TOP_K_ALLELES']}):")
    print(ac[ac.in_panel].to_string())
    if len(panel) < cfg["TOP_K_ALLELES"]:
        print(f"   CẢNH BÁO: panel chỉ còn {len(panel)} allele. Hạ MIN_POS_PER_ALLELE "
              f"(đang {cfg['MIN_POS_PER_ALLELE']}) hoặc MIN_STUDIES (đang {cfg['MIN_STUDIES']}).")

    pp = p[p.allele.isin(panel)]

    # ---------------- 3. ngưỡng pool protein (bảng 6.2) ---------------- #
    per_prot = pp.groupby("protein").agg(n_pos=("peptide", "size"),
                                         group_id=("group_id", "first"))
    need = cfg["N_TRAIN_PROTEINS"] + cfg["N_VAL_PROTEINS"] + cfg["N_TEST_PROTEINS"]
    print(f"\n[6.2] Ngưỡng MIN_LIGANDS_PER_PROTEIN (cần tối thiểu {need:,} protein):")
    for thr in (1, 2, 3, 5, 10, 20, 50):
        s = per_prot[per_prot.n_pos >= thr]
        flag = "" if len(s) >= need else "  <-- KHÔNG ĐỦ"
        print(f"   >= {thr:>3}: {len(s):>7,} protein | {int(s.n_pos.sum()):>9,} dương | "
              f"{s.group_id.nunique():>7,} group{flag}")
    thr = cfg["MIN_LIGANDS_PER_PROTEIN"]
    pool = per_prot[per_prot.n_pos >= thr]
    assert len(pool) >= need, (
        f"Pool chỉ có {len(pool):,} protein ở ngưỡng {thr}, cần {need:,}. "
        f"Hạ MIN_LIGANDS_PER_PROTEIN hoặc giảm số protein mỗi tập.")
    print(f"   -> dùng ngưỡng {thr}: pool {len(pool):,} protein, {pool.group_id.nunique():,} group")

    # ---------------- 4. chia group thành train/val/test ---------------- #
    targets = [("train", cfg["N_TRAIN_PROTEINS"]), ("val", cfg["N_VAL_PROTEINS"]),
               ("test", cfg["N_TEST_PROTEINS"])]

    # Bỏ qua group quá lớn. Gom cụm tương đồng và union-find có thể nối cả một họ
    # protein thành một khối; nếu khối đó rơi vào một tập thì tập ấy không còn đại
    # diện, và việc nó rơi vào đâu chỉ là may rủi của seed.
    cap_g = max(1, int(cfg["MAX_GROUP_FRAC"] * min(t for _, t in targets)))
    gall = pool.groupby("group_id").size()
    big = gall[gall > cap_g]
    n_skipped_prot = 0
    if len(big):
        n_skipped_prot = int(big.sum())
        lost = int(pool.loc[pool.group_id.isin(big.index), "n_pos"].sum())
        print(f"   bỏ qua {len(big):,} group lớn hơn {cap_g} protein: {n_skipped_prot:,} protein, "
              f"{lost:,} dương (group lớn nhất {int(big.max()):,} protein)")
        pool = pool[~pool.group_id.isin(big.index)]
        assert len(pool) >= need, (
            f"Sau khi bỏ group quá lớn, pool chỉ còn {len(pool):,} protein, cần {need:,}. "
            f"Hạ MIN_LIGANDS_PER_PROTEIN hoặc nâng MAX_GROUP_FRAC.")
        print(f"   pool còn {len(pool):,} protein, {pool.group_id.nunique():,} group")

    gsize = pool.groupby("group_id").size().sort_values(ascending=False)
    order = sorted(gsize.index, key=lambda g: H(SEED, f"group|{g}"))
    assign, got = {}, {k: 0 for k, _ in targets}
    gi = 0
    for name, tgt in targets:
        while got[name] < tgt and gi < len(order):
            g = order[gi]; gi += 1
            assign[g] = name
            got[name] += int(gsize[g])
    unused = len(order) - gi
    print(f"\nChia theo group (seed {SEED}): " +
          " | ".join(f"{k} {got[k]:,}/{t:,} protein" for k, t in targets) +
          f" | còn {unused:,} group chưa dùng")

    prot_split = pool.assign(split=pool.group_id.map(assign)).dropna(subset=["split"])
    prot_split.reset_index().to_csv(f"{D['final']}/protein_split.csv", index=False)

    # ---------------- 5. allele holdout, T, E ---------------- #
    hold = [a for a in (cfg["HOLDOUT_ALLELES"] or []) if a in panel]
    miss = [a for a in (cfg["HOLDOUT_ALLELES"] or []) if a not in panel]
    if miss:
        print(f"CẢNH BÁO: allele holdout {miss} không nằm trong panel. Chọn thay bằng băm.")
    if len(hold) < cfg["N_HOLDOUT"]:
        cand = sorted([a for a in panel[1:] if a not in hold], key=lambda a: H(SEED, "holdout|" + a))
        hold += cand[:cfg["N_HOLDOUT"] - len(hold)]
    T = pd.Timestamp(cfg["T"]) if cfg["T"] else d_dl - pd.DateOffset(months=24)
    E = pd.Timestamp(cfg["E"]) if cfg["E"] else d_dl - pd.DateOffset(months=6)
    assert T < E, "T phải trước E"
    assert E <= d_dl - pd.Timedelta(days=180), \
        "E phải cách ngày tải ít nhất 6 tháng (IEDB trễ khoảng 8 tuần giữa công bố và nhập liệu)"
    print(f"allele holdout (E6): {hold} | T={T.date()} E={E.date()} (ngày tải {d_dl.date()})")

    # ---------------- 5b. dương theo năm (căn cứ chọn T) ---------------- #
    yr = pp.assign(psplit=pp.protein.map(prot_split.split),
                   year=pd.to_datetime(pp.first_date).dt.year).dropna(subset=["psplit", "year"])
    yr["year"] = yr.year.astype(int)
    tab = yr.groupby(["year", "psplit"]).size().unstack(fill_value=0)
    for c in ("train", "val", "test"):
        if c not in tab:
            tab[c] = 0
    tab = tab[["train", "val", "test"]]
    tab["test_cum_sau"] = tab["test"][::-1].cumsum()[::-1] - tab["test"]
    print(f"\n[T] Dương theo NĂM công bố (cột cuối = số dương trên protein test nếu chọn T = cuối năm đó):")
    print(tab.to_string())
    print(f"   T đang đặt = {T.date()} -> test_temporal lấy phần sau năm {T.year}")

    # ---------------- 6. kích thước 5 tập (bảng 6.3) ---------------- #
    q = pp.assign(psplit=pp.protein.map(prot_split.split)).dropna(subset=["psplit"])
    q = q.dropna(subset=["first_date"])
    q = q[q.first_date <= E]
    is_hold = q.allele.isin(hold)
    late = q.first_date > T
    sets = {
        "train": q[(q.psplit == "train") & ~is_hold & ~late],
        "val": q[(q.psplit == "val") & ~is_hold & ~late],
        "test": q[(q.psplit == "test") & ~is_hold & ~late],
        "test_temporal": q[(q.psplit == "test") & ~is_hold & late],
        "test_unseen_allele": q[(q.psplit == "test") & is_hold],
    }
    print("\n[6.3] Kích thước năm tập (peptide dương, chưa tính decoy):")
    rows = []
    for k, v in sets.items():
        rows.append(dict(tap=k, n_pos=len(v), n_protein=v.protein.nunique(),
                         n_allele=v.allele.nunique(), n_study=v.pmids.fillna("").str.split(";")
                         .explode().loc[lambda s: s != ""].nunique()))
    rep = pd.DataFrame(rows)
    print(rep.to_string(index=False))
    for k in ("test_temporal", "test_unseen_allele"):
        n = int(rep.loc[rep.tap == k, "n_pos"].iloc[0])
        r = rep.loc[rep.tap == k].iloc[0]
        if n < 200:
            print(f"   CẢNH BÁO: {k} chỉ có {n:,} peptide dương. Quá nhỏ để kết luận; "
                  f"cân nhắc nới sang cả protein val, hoặc ghi rõ hạn chế.")
        if int(r.n_study) < 5 or int(r.n_allele) < 5:
            print(f"   CẢNH BÁO: {k} chỉ gồm {int(r.n_study)} nghiên cứu và {int(r.n_allele)} allele. "
                  f"Nó đo mấy thí nghiệm cụ thể chứ không đo 'dữ liệu mới hơn'. "
                  f"Đổi T, hoặc bỏ cách đánh giá này và ghi rõ lý do.")
    print("\nDương theo độ dài x tập:")
    print(pd.concat([v.assign(tap=k) for k, v in sets.items()]).groupby(["length", "tap"]).size()
          .unstack(fill_value=0).to_string())
    print("\nDương theo allele x tập:")
    allsets = pd.concat([v.assign(tap=k) for k, v in sets.items()])
    print(allsets.groupby(["allele", "tap"]).size().unstack(fill_value=0).to_string())

    # ---------------- 7. lưu ---------------- #
    sel = dict(lengths=Lhs, max_pos_tier=cfg["MAX_POS_TIER"], panel=panel, holdout=hold,
               max_group_proteins=cap_g, n_proteins_skipped_big_group=n_skipped_prot,
               T=str(T.date()), E=str(E.date()), download_date=str(d_dl.date()),
               min_ligands_per_protein=thr, seed=SEED,
               n_proteins={k: int(got[k]) for k, _ in targets},
               targets={k: int(t) for k, t in targets},
               n_groups={k: int(sum(1 for g, s in assign.items() if s == k)) for k, _ in targets})
    json.dump(sel, open(f"{D['final']}/selection.json", "w"), indent=1)
    json.dump({str(g): s for g, s in assign.items()}, open(f"{D['final']}/splits.json", "w"), indent=1)
    rep.to_csv(f"{D['final']}/split_sizes.csv", index=False)
    mark_done(f"{D['final']}/s3.done.json", panel=len(panel), **{k: int(got[k]) for k, _ in targets})
    print(f"\ns3 xong. Hài lòng thì chạy s4_build; muốn đổi thì sửa config rồi chạy lại s3.")
    return sel


if __name__ == "__main__":
    run(make_cfg())
