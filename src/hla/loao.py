# -*- coding: utf-8 -*-
"""L: leave-one-allele-out. Allele CHƯA TỪNG THẤY khi huấn luyện.

Với mỗi allele a (không nằm trong allele holdout cố định) và mỗi mô hình:
  - huấn luyện trên dev, BỎ HẲN mọi hàng của a (dương và decoy), validation cũng bỏ a;
  - kiểm tra trên các hàng của a trong conv_test (protein chưa thấy, allele chưa thấy);
  - so với mô hình "seen" huấn luyện trên TẤT CẢ allele, kiểm tra trên cùng các hàng đó.
Mỗi (allele, mô hình) có hai con số: unseen_auprc và seen_auprc; chênh = cái giá của allele chưa thấy.
Câu hỏi của S2: pseudosequence có giúp allele lạ so với none và id không, và có phụ thuộc allele đó là
twin / intermediate / isolated so với các allele còn lại không (lớp lấy từ panel_allele_table.csv).

Mô hình id: embedding của allele lạ chưa từng được học, nên thay bằng TRUNG BÌNH embedding của các allele đã
thấy (bản id tốt nhất có thể làm khi không có thông tin).
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
import torch

from .metrics import evaluate, point_metrics
from .results import ResultStore


def loao_model_names(S):
    """Mô hình của L: cfg.loao_models, hoặc (mặc định) main ở ba chế độ allele free / id / reliant, trên đầu vào của main."""
    if S.cfg.loao_models:
        return list(S.cfg.loao_models)
    M = S.cfg.main
    return [f"plm:{M}!{m}#{S.main_plm}" if S.cfg.main_input == "plm" else f"{M}!{m}" for m in ("free", "id", "reliant")]


def panel_info(cfg, log):
    p = cfg.panel_table
    if not p:
        p = os.path.join(cfg.ds_dir, "panel_allele_table.csv")
    if not p or not os.path.exists(p):
        log("không thấy panel_allele_table.csv: lớp allele = unknown")
        return pd.DataFrame(columns=["cls", "nn_allele", "nn_dseq"])
    t = pd.read_csv(p)
    col = "allele" if "allele" in t.columns else t.columns[0]
    t = t.rename(columns={col: "allele"}).set_index("allele")
    t["cls"] = t["neighbour_type"] if "neighbour_type" in t else "unknown"
    for c in ("nn_allele", "nn_dseq"):
        if c not in t:
            t[c] = np.nan
    log(f"lớp allele lấy từ {p}")
    return t[["cls", "nn_allele", "nn_dseq"]]


class LOAO:
    def __init__(self, S):
        self.S = S
        cfg = S.cfg
        self.path = f"{cfg.out_dir}/loao_rows.csv"
        self.rows = pd.read_csv(self.path).to_dict("records") if os.path.exists(self.path) else []
        self.done = {(r["allele"], r["model"], r["seed"]) for r in self.rows}
        self.info = panel_info(cfg, S.log)
        self.models = [S.canonical(m) for m in loao_model_names(S)]

    def candidates(self):
        S = self.S
        d = S.data.test_set(S.cfg.primary_split, S.cfg.train_neg)
        pos = pd.Series(d.al[d.y == 1]).value_counts()
        mn = int(self.S.cfg.loao_min_pos or S.cfg.min_per_allele_test)
        pool = S.cfg.loao_alleles or sorted(pos.index)
        return [a for a in pool if a in pos.index and pos[a] >= mn and a not in S.data.hold], mn

    def run_seed(self):
        S, cfg = self.S, self.S.cfg
        d = S.data.test_set(cfg.primary_split, cfg.train_neg)
        cand, mn = self.candidates()
        S.log(f"LOAO seed {S.seed}: {len(cand)} allele (>= {mn} dương trong conv_test, không phải allele holdout), "
              f"mô hình {self.models}")
        if all((a, nm, S.seed) in self.done for a in cand for nm in self.models):
            return
        seen = {nm: S.model(nm).score(d) for nm in self.models}       # huấn luyện trên mọi allele
        for a in cand:
            mt, mv = S.TR.al != a, S.VA.al != a
            trn, van = S.TR.sub(mt), S.VA.sub(mv)
            mask = d.al == a
            dd = d.sub(mask)
            groups = pd.factorize(dd.pep)[0]
            for nm in self.models:
                if (a, nm, S.seed) in self.done:
                    continue
                sp = S.spec(nm)
                S._reseed(f"{nm}|loao|{a}")
                net, tag = S.train_net(sp, trn, van)
                if sp.net_mode == "id":      # allele lạ: embedding trung bình của các allele đã thấy
                    with torch.no_grad():
                        W = net.ae2.weight
                        W[S.data.aidx[a]] = W[torch.tensor(np.unique(trn.aid), device=W.device)].mean(0)
                s = S.predict(net, S._ins(dd, tag))
                ev = evaluate(dd.y, s, groups, S.rng, cfg.n_boot)
                ap_seen = point_metrics(dd.y, seen[nm][mask])[1]
                info = self.info
                r = dict(allele=a, model=nm, seed=S.seed,
                         cls=info.cls.get(a, "unknown") if len(info) else "unknown",
                         nn_allele=info.nn_allele.get(a, np.nan) if len(info) else np.nan,
                         nn_dseq=info.nn_dseq.get(a, np.nan) if len(info) else np.nan,
                         n_pos=ev["n_pos"], n_neg=ev["n_neg"], chance=ev["chance_auprc"],
                         unseen_auprc=ev["auprc"], unseen_lo=ev["auprc_lo"], unseen_hi=ev["auprc_hi"],
                         unseen_auroc=ev["auroc"], seen_auprc=ap_seen)
                self.rows.append(r)
                self.done.add((a, nm, S.seed))
                pd.DataFrame(self.rows).to_csv(self.path, index=False)
                S.log(f"   [seed {S.seed}] {a:<12} {nm:<14} unseen AUPRC={r['unseen_auprc']:.3f} "
                      f"[{r['unseen_lo']:.3f}-{r['unseen_hi']:.3f}]  seen={ap_seen:.3f}  "
                      f"(chance {r['chance']:.3f}, n_pos {r['n_pos']})")

    def tables(self):
        S, out = self.S, self.S.cfg.out_dir
        R = pd.DataFrame(self.rows)
        if R.empty:
            return
        A = R.groupby(["allele", "cls", "model"], dropna=False).agg(
            unseen=("unseen_auprc", "mean"), unseen_sd=("unseen_auprc", "std"), seen=("seen_auprc", "mean"),
            n_pos=("n_pos", "mean"), nn_dseq=("nn_dseq", "first"), seeds=("seed", "nunique")).reset_index()
        A["seen_minus_unseen"] = A.seen - A.unseen
        A.round(4).to_csv(f"{out}/loao_per_allele.csv", index=False)
        S.log("\n=== LOAO: AUPRC trên allele chưa từng thấy (trung bình qua seed) ===")
        S.log(A.pivot_table(index=["allele", "cls"], columns="model", values="unseen", dropna=False).round(3).to_string())

        C = A.groupby(["cls", "model"]).agg(n_allele=("allele", "nunique"), unseen=("unseen", "mean"),
                                            seen=("seen", "mean")).reset_index()
        C.round(4).to_csv(f"{out}/loao_by_class.csv", index=False)
        S.log("\n=== Theo lớp allele (trung bình qua allele) ===")
        S.log(C.round(3).to_string(index=False))

        none_nm = next((m for m in self.models if S.spec(m).net_mode == "none"), None)
        if none_nm:
            base = A[A.model == none_nm].set_index("allele").unseen
            G = A[A.model != none_nm].copy()
            G["gain_vs_none"] = G.unseen.values - base.reindex(G.allele).values
            gc = G.groupby(["cls", "model"]).agg(n_allele=("allele", "nunique"), gain=("gain_vs_none", "mean"),
                                                 gain_sd=("gain_vs_none", "std")).reset_index()
            gc.round(4).to_csv(f"{out}/loao_gain_by_class.csv", index=False)
            S.log(f"\n=== Lợi ích so với {none_nm} (AUPRC), theo lớp allele ===")
            S.log(gc.round(3).to_string(index=False))
            from scipy.stats import spearmanr
            for nm, g in G.groupby("model"):
                g = g.dropna(subset=["nn_dseq"])
                if len(g) >= 5:
                    rho = spearmanr(g.nn_dseq, g.gain_vs_none)
                    S.log(f"   {nm}: Spearman(khoảng cách tới allele gần nhất, lợi ích so với none) = "
                          f"{rho.correlation:.2f} (p={rho.pvalue:.3f}, {len(g)} allele)")
        S.log(f"\nĐã ghi {out}/loao_per_allele.csv, loao_by_class.csv, loao_gain_by_class.csv")
