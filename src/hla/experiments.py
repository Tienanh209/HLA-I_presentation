# -*- coding: utf-8 -*-
"""Các thí nghiệm. Mỗi thí nghiệm là một hàm sinh danh sách Job (khai báo), nên có thể in kế hoạch mà không huấn luyện.

Mọi mô hình trong A, B, C chạy HAI phiên bản (hậu tố !free / !reliant): cột chênh (reliant - free)
là câu hỏi của S2: allele giúp được bao nhiêu, ở đâu. hgat, hgatv2 chỉ có !reliant (cần các nút của rãnh HLA).

  A  Ablation: đầu vào (aac | one-hot | PLM chính) x classifier (LR | main).
       aac+LR, one-hot+LR, PLM+LR, aac+main, one-hot+main, PLM+main (main = plm:<main>#<PLM chính>)
  B  Encoder peptide nào tốt nhất: cố định classifier (mặc định main), đổi encoder
       (one-hot, BLOSUM, ProtBert, ProtT5, ESM-2 150M/650M, ESM C 300M/600M; embedding từng vị trí).
       b_arch=mlp quay về thiết kế cũ (MLP; mean / từng vị trí / one-hot + từng vị trí).
  C  Classifier nào: cnn, mcnn, convnext, convnextv2, bilstm, gat, gatv2 (hgat, hgatv2 thêm qua archs), trên đầu vào của
       main (main_input = onehot | plm); c_plm_archs chạy lại thêm vài classifier trên PLM chính.
  D..H, L, T dùng main với main_input như C (mặc định one-hot: không cần cache PLM, nhanh hơn nhiều).

  D  Ma trận decoy N1/N2/N3 (huấn luyện x kiểm tra)
  E  Mã hoá allele none / id / pseudo, từng allele, và allele holdout cố định
  F  Dữ liệu công bố sau mốc T          G  Tái khám phá anchor (đột biến từng vị trí)
  H  Rò rỉ theo nghiên cứu              L  Leave-one-allele-out (module loao)
  K  So với công cụ đã công bố (MHCflurry, NetMHCpan...) trên cùng hàng test (module baselines)
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Iterator

import numpy as np
import pandas as pd
import torch

from .data import L as PEPLEN, POS34
from .loao import loao_model_names

FR = ("free", "reliant")


@dataclass(frozen=True)
class Job:
    exp: str
    model: str
    split: str
    neg: str
    per_allele: bool = False


def _primary(S):
    return S.cfg.primary_split, S.cfg.train_neg


# ====================================================================== A, B, C
def jobs_A(S) -> Iterator[Job]:
    """Bảng 2x2: đầu vào (aac | PLM chính) x classifier (LR | main). Ô cuối là mô hình main."""
    sp, neg = _primary(S)
    tag, M = S.main_plm, S.cfg.main
    for m in FR:
        yield Job("A", f"lr:aac!{m}", sp, neg)                # aac + LR: chỉ thành phần acid amin
        yield Job("A", f"lr:onehot!{m}", sp, neg)             # one-hot + LR: có vị trí nhưng không PLM, vẫn tuyến tính
        yield Job("A", f"lr:esmpos!{m}#{tag}", sp, neg)       # PLM + LR: embedding từng vị trí, vẫn tuyến tính
        yield Job("A", f"{M}!{m}#aac", sp, neg)               # aac + main: cùng mạng main nhưng đầu vào là aac
        yield Job("A", f"{M}!{m}", sp, neg)                   # one-hot + main: có vị trí, không PLM (cùng giao thức với các ô khác)
        yield Job("A", f"plm:{M}!{m}#{tag}", sp, neg)         # PLM + main (main)


def jobs_B(S) -> Iterator[Job]:
    """Encoder peptide nào tốt nhất: cùng classifier (mặc định main), đổi encoder."""
    sp, neg = _primary(S)
    arch = S.cfg.b_arch if S.cfg.b_arch != "main" else S.cfg.main
    if arch == "mlp":                                          # thiết kế cũ
        for m in FR:
            for ft in ("onehot", "blosum", "aacdpc"):
                yield Job("B", f"mlp:{ft}!{m}", sp, neg)
        for tag in S.cfg.plm_list:
            for ft in ("esmmean", "esmpos", "ohesmpos"):
                for m in FR:
                    yield Job("B", f"mlp:{ft}!{m}#{tag}", sp, neg)
        return
    for m in FR:
        yield Job("B", f"{arch}!{m}", sp, neg)                 # one-hot (embedding học được cho 20 acid amin)
        yield Job("B", f"{arch}!{m}#blosum", sp, neg)
    for tag in S.cfg.plm_list:
        for m in FR:
            yield Job("B", f"plm:{arch}!{m}#{tag}", sp, neg)


def _var_names(S, nm):
    """Các lần huấn luyện của một mô hình độ dài biến thiên: mỗi phần tử của cfg.var_train một lần
    (vd '@r5N2' = 1:5 chỉ N2, '@r5' = 1:5 trộn ba loại; "" = loại decoy mặc định train_neg)."""
    if "@" in nm:
        return [nm]
    return [nm + (f"@{t}" if t else "") for t in S.cfg.var_train]


def jobs_C(S, dry=False) -> Iterator[Job]:
    sp, neg = _primary(S)
    if S.cfg.var_input:                                    # độ dài biến thiên: danh sách mô hình tường minh, chỉ allele-free
        splits = [sp] + (["ext_novel"] if sp == "test" else [])
        for nm in S.cfg.var_models:
            for trained in _var_names(S, nm):              # huấn luyện riêng từng loại decoy
                for split in splits:
                    for tneg in S.cfg.r_tests:             # rồi kiểm tra cả ba loại: ma trận (huấn luyện x kiểm tra) như D
                        yield Job("C", trained, split, tneg)
        return
    for arch in S.cfg.archs:
        for m in FR:
            if arch.startswith("hgat") and m == "free":
                continue                                   # hgat cần các nút rãnh HLA
            yield Job("C", _model_name(S, arch, m), sp, neg, True)
    if S.cfg.main_input == "onehot":                       # chạy lại một số classifier trên PLM chính (tuỳ chọn)
        for arch in (S.cfg.c_plm_archs or []):
            for m in FR:
                if arch.startswith("hgat") and m == "free":
                    continue
                yield Job("C", f"plm:{arch}!{m}#{S.main_plm}", sp, neg, True)


# ====================================================================== D..H, T
def _model_name(S, arch, amode):
    """Tên mô hình `arch` ở một chế độ allele (free | id | reliant), trên đầu vào của main (main_input)."""
    return f"plm:{arch}!{amode}#{S.main_plm}" if S.cfg.main_input == "plm" else f"{arch}!{amode}"


def _main_name(S, amode):
    return _model_name(S, S.cfg.main, amode)


def jobs_D(S) -> Iterator[Job]:
    nm = _main_name(S, "reliant")
    for trn in ("N1", "N2", "N3"):
        for tneg in ("N1", "N2", "N3"):
            yield Job("D", f"{nm}@{trn}", S.cfg.primary_split, tneg)


def jobs_E(S) -> Iterator[Job]:
    sp, neg = _primary(S)
    tag = S.main_plm
    for a in (S.cfg.e_archs or [S.cfg.main]):
        for m in ("free", "id", "reliant"):
            nm = _model_name(S, a, m)
            yield Job("E", nm, sp, neg, True)
            yield Job("E", nm, "allele_holdout", neg, True)      # bị bỏ nếu không có allele holdout


def jobs_F(S) -> Iterator[Job]:
    M, neg = S.cfg.main, S.cfg.train_neg
    if S.cfg.var_input:                                    # mạng độ dài biến thiên: không có LR, không có allele
        names = [t for n in dict.fromkeys([_main_name(S, "free")] + list(S.cfg.var_models)) for t in _var_names(S, n)]
    else:
        names = ["lr:onehot!reliant"] + ([f"{M}!reliant"] if S.cfg.main_input == "plm" else []) \
            + [_main_name(S, "free"), _main_name(S, "reliant")]
    old, new = (("test_pre", "test_post") if S.cfg.primary_split == "test" else ("conv_test", "temporal"))
    for nm in names:
        yield Job("F", nm, new, neg, True)
        yield Job("F", nm, old, neg)


def jobs_H(S) -> Iterator[Job]:
    M, neg = S.cfg.main, S.cfg.train_neg
    for nm in dict.fromkeys([f"{M}!reliant", _main_name(S, "reliant")]):      # one-hot, và PLM nếu main_input=plm
        yield Job("H", nm, S.cfg.primary_split, neg)
        yield Job("H", f"{nm}@S", "study_holdout", neg)


def tune_configs(S):
    """Danh sách (nhãn, hậu tố '~k=v') của T: cấu hình mặc định rồi từng tham số một đổi sang mỗi giá trị trong tune_grid.
    Bỏ cấu hình trùng mặc định hoặc dmodel không chia hết cho heads (hợp lệ khi gộp với giá trị mặc định của tham số kia)."""
    c = S.cfg
    default = dict(layers=c.gat_layers, heads=c.heads, dmodel=c.dmodel, window=c.gat_window, gat_dropout=c.gat_dropout,
                   ffn_mult=c.ffn_mult, head_hidden=c.head_hidden, head_dropout=c.head_dropout, embed_dim=c.embed_dim,
                   lr=c.lr, weight_decay=c.weight_decay, batch=c.batch, epochs=c.epochs)
    out, skipped = [("default", "")], []
    for k, vals in c.tune_grid.items():
        for v in vals:
            if v == default[k]:
                continue
            cfg = dict(default, **{k: v})
            if cfg["dmodel"] % cfg["heads"]:
                skipped.append(f"{k}={v}")
                continue
            out.append((f"{k}={v}", f"~{k}={v}"))
    return out, skipped


def jobs_T(S, dry=False) -> Iterator[Job]:
    sp, neg = _primary(S)
    cfgs, skipped = tune_configs(S)
    if skipped and not dry:
        S.log(f"   T: bỏ cấu hình dmodel không chia hết cho heads: {skipped}")
    for amode in S.cfg.tune_alleles:                       # reliant và free: allele có đổi siêu tham số tốt nhất không?
        base = _main_name(S, amode)
        tail = f"@{S.cfg.var_train[0]}" if S.cfg.var_input and S.cfg.var_train and S.cfg.var_train[0] else ""   # T: chỉ phần tử đầu của var_train
        for _, suffix in cfgs:
            yield Job("T", base + suffix + tail, sp, neg)


def jobs_R(S) -> Iterator[Job]:
    """R: huấn luyện main (allele-free) ở các tỉ lệ âm 1:k (r_ratios) rồi đánh giá trên CÙNG tập test (tỉ lệ kiểm tra cố định)."""
    base = _main_name(S, "free")
    sps = [S.cfg.primary_split] + [x for x in ("test_post", "ext_test") if S.cfg.primary_split == "test"]
    trains = [t for t in ("N1", "N2", "N3") if t in S.cfg.r_tests] if S.cfg.r_by_type else [""]
    for r in S.cfg.r_ratios:
        for t in trains:
            for sp in sps:
                for tneg in S.cfg.r_tests:
                    yield Job("R", f"{base}@r{r}{t}", sp, tneg)


def jobs_K(S) -> Iterator[Job]:
    """K: main (allele-reliant, pan-allele nên so được với công cụ ngoài) trên các tập test của k_splits.
    Điểm công cụ ngoài được nhập riêng bởi baselines.import_scores. Với var_input (allele-free), chỉ nhập điểm ngoài."""
    if S.cfg.var_input:
        return
    for split in S.cfg.k_splits:
        yield Job("K", _main_name(S, "reliant"), split, S.cfg.train_neg, True)


JOBS = {"A": jobs_A, "B": jobs_B, "C": jobs_C, "D": jobs_D, "E": jobs_E, "F": jobs_F, "H": jobs_H, "K": jobs_K, "R": jobs_R, "T": jobs_T}
TITLES = {
    "A": "A: ablation 2x2, đầu vào (aac | PLM chính) x classifier (LR | main); free và reliant",
    "B": "B: encoder peptide nào tốt nhất (cùng classifier, cùng số hàng; free và reliant)",
    "C": "C: classifier nào (đầu vào của main: main_input; free và reliant)",
    "D": "D: ma trận decoy (huấn luyện x kiểm tra), main",
    "E": "E: mã hoá allele (free / id / reliant) trên main, từng allele, và allele chưa từng thấy",
    "F": "F: dữ liệu công bố sau T",
    "G": "G: tái khám phá anchor (đột biến từng vị trí), main",
    "H": "H: rò rỉ theo nghiên cứu",
    "K": "K: main so với công cụ đã công bố trên cùng hàng test",
    "R": "R: tỉ lệ âm khi huấn luyện (1:k, trộn N1+N2+N3), cùng tập test",
    "L": "L: leave-one-allele-out (main: free / id / reliant)",
    "T": "T: siêu tham số của main (từng tham số một; chọn theo AUPRC validation)",
}


def chance_row(S):
    """Dòng 'chance' của A: AUPRC của dự đoán ngẫu nhiên = tỉ lệ dương."""
    sp, neg = _primary(S)
    key = f"{sp}|{neg}"
    if S.store.has("A", "chance", key, S.seed):
        return
    d = S.data.test_set(sp, neg)
    c = float(d.y.mean())
    S.store.add(dict(exp="A", model="chance", test_set=key, test_neg=neg, train_neg=neg, n_train=S.TR.n, plm="",
                     seed=S.seed, n_pos=int(d.y.sum()), n_neg=int((1 - d.y).sum()), chance_auprc=c,
                     auroc=.5, auroc_lo=.5, auroc_hi=.5, auprc=c, auprc_lo=c, auprc_hi=c,
                     rec90=0, rec90_lo=0, rec90_hi=0))


def run_jobs(S, code):
    """Chạy các Job của một thí nghiệm. Một mô hình lỗi chỉ bỏ qua mô hình đó, không dừng cả lượt."""
    last = None
    for job in JOBS[code](S):
        if job.split == "allele_holdout" and not S.data.hold:
            continue
        tag = S.spec(job.model).plm
        if tag and last and tag != last:
            S.plm.free()                     # trả VRAM trước khi nạp PLM kế tiếp
        last = tag or last
        try:
            S.evaluate(job.exp, job.model, job.split, job.neg, job.per_allele)
        except Exception as e:               # noqa: BLE001
            S.log(f"   bỏ {job.model}: {type(e).__name__}: {str(e)[:170]}")
            S.failures.append((f"{job.exp} {job.model} {job.split}", f"{type(e).__name__}: {str(e)[:120]}"))
    S.plm.free()


def print_plan(S):
    """In danh sách mô hình sẽ huấn luyện, không huấn luyện gì."""
    for code in S.cfg.run:
        S.log(f"\n=== {TITLES[code]}")
        if code in JOBS:
            seen, n = set(), 0
            gen = jobs_C(S, dry=True) if code == "C" else jobs_T(S, dry=True) if code == "T" else JOBS[code](S)
            for j in gen:
                k = (j.model, j.split, j.neg)
                if k in seen:
                    continue
                seen.add(k)
                n += 1
                S.log(f"   {j.model:<34} {j.split:<15} neg={j.neg}{'  +từng allele' if j.per_allele else ''}")
            S.log(f"   -> {n} lượt đánh giá")
        elif code == "G":
            S.log(f"   mô hình {_main_name(S, 'reliant')}, đột biến từng vị trí (x{S.cfg.anchor_reps}) trên tối đa "
                  f"{S.cfg.anchor_max_pos} dương mỗi allele của {S.cfg.primary_split}")
        elif code == "L":
            S.log(f"   mô hình {loao_model_names(S)}, mỗi allele đủ dương bị bỏ khỏi huấn luyện lần lượt")


# ====================================================================== G, bản đồ attention
def run_anchor(S):
    """G: với mỗi allele, làm hỏng từng vị trí của peptide dương và đo điểm tụt. Vị trí quan trọng nhất
    có trùng P2 / P9 (anchor) và có tương quan với độ thông tin của motif trong train không?"""
    from scipy.stats import spearmanr
    fn = f"{S.cfg.out_dir}/anchor_seed{S.seed}.csv"
    if os.path.exists(fn):
        S.log(f"   anchor đã có {fn}, bỏ qua")
        return
    sc = S.model(_main_name(S, "reliant")).score
    d = S.data.test_set(S.cfg.primary_split, S.cfg.train_neg)
    TR = S.TR
    bgf = np.bincount(TR.P[TR.y == 0].ravel(), minlength=21)[:20] + 1
    bgf = bgf / bgf.sum()
    out = []
    for a in sorted(set(d.al[d.y == 1])):
        m = (d.al == a) & (d.y == 1)
        if m.sum() < S.cfg.min_per_allele_test:
            continue
        dd = d.sub(m)
        if dd.n > S.cfg.anchor_max_pos:                     # chặn số peptide phải embed tạm (PLM tính theo chuỗi)
            dd = dd.sub(np.sort(S.rng.choice(dd.n, S.cfg.anchor_max_pos, replace=False)))
        base = sc(dd)
        imp = []
        for pos in range(PEPLEN):
            drops = []
            for _ in range(S.cfg.anchor_reps):
                P = dd.P.copy()
                P[:, pos] = S.rng.choice(20, size=dd.n, p=bgf)
                drops.append((base - sc(dd.with_peptide_codes(P))).mean())
            imp.append(float(np.mean(drops)))
        trp = TR.P[(TR.y == 1) & (TR.al == a)]
        if len(trp) > 30:
            ic = []
            for i in range(PEPLEN):
                f = (np.bincount(trp[:, i], minlength=21)[:20] + 0.5) / (len(trp) + 10)
                ic.append(float(np.sum(f * np.log2(f / bgf))))
            rho = spearmanr(imp, ic).correlation
        else:
            rho = np.nan
        top2 = sorted(int(x) for x in np.argsort(imp)[-2:] + 1)
        out.append(dict(allele=a, n_pos=int(m.sum()), n_used=int(dd.n), top2_importance=f"P{top2[0]},P{top2[1]}",
                        P2_P9_in_top2=top2 == [2, 9], spearman_importance_vs_IC=rho,
                        **{f"imp_P{i + 1}": imp[i] for i in range(PEPLEN)}))
        S.log(f"   {a:<12} top-2: P{top2[0]}, P{top2[1]}   spearman(importance, IC)={rho:.2f}")
    pd.DataFrame(out).assign(seed=S.seed).to_csv(fn, index=False)


def save_attention_map(S, name="hgat!reliant"):
    """Attention trung bình (9 vị trí peptide x 34 residue rãnh) của hgat, mỗi allele. Nếu P2 và P9 dồn attention
    vào các residue của túi B và túi F thì mô hình đã học đúng sinh học."""
    tag = "" if name.startswith("hgat!") else "_" + name.split("!")[0]      # hgat giữ tên file cũ
    fn = f"{S.cfg.out_dir}/attn_map{tag}_seed{S.seed}.csv"
    if os.path.exists(fn):
        return
    m = S.model(name).net
    if getattr(m, "base", "") != "hgat":
        S.log("   không có mô hình hgat để vẽ attention")
        return
    d = S.data.test_set(S.cfg.primary_split, S.cfg.train_neg)
    d = d.sub(d.y == 1)
    out = []
    for a in sorted(set(d.al)):
        dd = d.sub(d.al == a)
        if dd.n < 30:
            continue
        X = torch.tensor(dd.P).to(S.dev)
        W = m.groove_attention(X, torch.tensor(dd.A).to(S.dev)).float().cpu().numpy().mean(0)    # (9, 34)
        for i in range(PEPLEN):
            out.append(dict(allele=a, pep_pos=i + 1, **{f"groove_{POS34[j]}": float(W[i, j]) for j in range(34)}))
    pd.DataFrame(out).assign(seed=S.seed).to_csv(fn, index=False)
    S.log(f"   đã lưu bản đồ attention: {fn}")


def run_experiment(S, code):
    S.log(f"\n=== {TITLES[code]} ===")
    if code == "H" and not S.data.has_study:
        S.log("   dataset không có pmids/parent: bỏ H")
        return
    if code == "A":
        chance_row(S)
    if code in JOBS:
        run_jobs(S, code)
    if code == "C":
        for nm in [f"{a}!reliant" for a in S.cfg.archs if a.startswith("hgat")]:
            try:
                save_attention_map(S, nm)
            except Exception as e:            # noqa: BLE001
                S.log(f"   bỏ bản đồ attention {nm}: {type(e).__name__} {str(e)[:120]}")
                S.failures.append((f"C attention_map {nm}", f"{type(e).__name__}: {str(e)[:120]}"))
    elif code == "G":
        run_anchor(S)
    elif code == "K":
        from .baselines import import_scores
        import_scores(S)
