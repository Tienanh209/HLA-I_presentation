# -*- coding: utf-8 -*-
"""
s8_figures.py — sinh hình cho bản thảo và slide từ kết quả của s6_experiments.

MỌI nhãn, tiêu đề và chú giải trong hình đều bằng TIẾNG ANH (hình đi vào bài báo
và slide tiếng Anh). Phần in ra màn hình thì bằng tiếng Việt.

Đọc:  results/runs/<RUN_NAME>/summary.csv, results.csv, anchor_seed*.csv, attn_map_seed*.csv
      results/runs/<DECOY_RUN>/summary.csv
Ghi:  figures/fig1_ablation.png ... fig7_anchor.png

Hình nào thiếu dữ liệu thì bỏ qua và báo, không làm hỏng các hình khác.

Chạy: python s8_figures.py   (hoặc import rồi gọi main())
"""
from __future__ import annotations

import json
import os
import re

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# s8 không phụ thuộc config.py, để chạy được cả khi chỉ có mỗi tệp này
BASE_DEFAULT = "/content/drive/MyDrive/s1156052/HLA-I_presentation"


def make_cfg(**kw) -> dict:
    c = dict(BASE=BASE_DEFAULT, RUN_NAME="main", DECOY_RUN="decoy")
    if os.environ.get("CFG_JSON"):
        c.update({k: v for k, v in json.loads(os.environ["CFG_JSON"]).items()
                  if k in ("BASE", "RUN_NAME", "DECOY_RUN")})
    c.update(kw)
    assert "s1156052" in c["BASE"].split(os.sep), f"BASE phải nằm trong thư mục s1156052 ({c['BASE']})"
    return c


def dirs(cfg: dict) -> dict:
    b = cfg["BASE"]
    return dict(figures=f"{b}/figures", runs=f"{b}/results/runs", tables=f"{b}/results/tables")


# ---- kiểu chung cho mọi hình ----
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.titlesize": 12, "axes.labelsize": 10.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
})
C_OH, C_PLM, C_ENS, C_REF = "#0055A4", "#D97706", "#2C7A4B", "#999999"
PRIMARY = "conv_test|N2"


def _title(ax, main, sub=None):
    """Tiêu đề và phụ đề đặt theo offset điểm, không theo tỉ lệ trục, nên không chồng nhau."""
    ax.set_title(main, loc="left", pad=22 if sub else 8)
    if sub:
        ax.annotate(sub, xy=(0, 1), xycoords="axes fraction", xytext=(0, 6),
                    textcoords="offset points", fontsize=8.5, color="#555", va="bottom")


def _save(fig, path, name):
    fig.savefig(path)
    plt.close(fig)
    print(f"   đã lưu {name}: {path}")


def _bars(ax, labels, vals, errs, colors, chance=None, xlabel="AUPRC"):
    y = np.arange(len(labels))
    ax.barh(y, vals, xerr=errs, color=colors, height=0.68,
            error_kw=dict(ecolor="#333", lw=1, capsize=3))
    ax.set_yticks(y); ax.set_yticklabels(labels); ax.invert_yaxis()
    ax.set_xlabel(xlabel)
    if chance is not None:
        ax.axvline(chance, color=C_REF, ls="--", lw=1.2)
        ax.text(chance, -0.75, f" chance = {chance:.3f}", color=C_REF, fontsize=8.5, va="bottom")
    for yi, (v, e) in enumerate(zip(vals, errs)):
        ax.text(v + (e if np.isfinite(e) else 0) + 0.012, yi, f"{v:.3f}",
                va="center", fontsize=8.5)
    ax.set_xlim(0, max(vals) * 1.17)


def load(cfg):
    D = dirs(cfg)
    out = {}
    for key, run in [("main", cfg["RUN_NAME"]), ("decoy", cfg["DECOY_RUN"])]:
        p = f"{D['runs']}/{run}/summary.csv"
        out[key] = pd.read_csv(p) if os.path.exists(p) else None
    out["dir"] = D
    out["run"] = f"{D['runs']}/{cfg['RUN_NAME']}"
    return out


def pick(S, exp=None, test_set=PRIMARY, models=None):
    """Lấy các dòng tóm tắt; nếu một mô hình có ở nhiều thí nghiệm thì giữ bản của `exp`."""
    if S is None: return pd.DataFrame()
    d = S[S.test_set == test_set]
    if exp is not None: d = d[d.exp == exp]
    if models is not None:
        d = d[d.model.isin(models)]
        d = d.set_index("model").reindex([m for m in models if m in set(d.model)]).reset_index()
    return d


# =========================================================================== #
# Fig 1 — thang ablation (A)
# =========================================================================== #
NICE_A = {"chance": "Chance", "lr:aac": "AA composition + LR",
          "lr:onehot": "One-hot + LR", "mlp:onehot": "One-hot + MLP",
          "cnn:pseudo": "One-hot + CNN", "plm:cnn": "ESM-2 + CNN",
          "plm:mcnn": "ESM-2 + mCNN"}


def fig1(X, cfg):
    d = pick(X["main"], "A", models=list(NICE_A))
    if len(d) < 3: print("   bỏ fig1: thiếu dữ liệu A"); return
    fig, ax = plt.subplots(figsize=(7.4, 0.52 * len(d) + 1.5))
    cols = [C_REF if m == "chance" else (C_PLM if m.startswith("plm") else C_OH) for m in d.model]
    _bars(ax, [NICE_A[m] for m in d.model], d.auprc.values, d.auprc_sd.fillna(0).values,
          cols, chance=float(d.chance.iloc[0]))
    _title(ax, "Ablation: what each component adds",
           f"9-mer HLA-I presentation · held-out test proteins · "
           f"mean ± s.d. over {int(d.seeds.max())} seeds")
    _save(fig, f"{X['dir']['figures']}/fig1_ablation.png", "fig1 ablation")


# =========================================================================== #
# Fig 2 — biểu diễn peptide (B): hai đường cong theo cỡ PLM
# =========================================================================== #
SIZES = ["8M", "35M", "150M", "650M"]
PARAMS = {"8M": 8, "35M": 35, "150M": 150, "650M": 650}


def fig2(X, cfg):
    S = pick(X["main"], "B")
    if len(S) < 5: print("   bỏ fig2: thiếu dữ liệu B"); return
    g = S.set_index("model")
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    series = [("esmpos", "ESM-2, per-position", C_PLM, "o-"),
              ("ohesmpos", "One-hot + ESM-2, per-position", C_ENS, "s-"),
              ("esmmean", "ESM-2, mean-pooled", "#8B2E8B", "^-")]
    for key, lab, col, st in series:
        xs, ys, es = [], [], []
        for s in SIZES:
            m = f"mlp:{key}#{s}"
            if m in g.index:
                xs.append(PARAMS[s]); ys.append(g.loc[m, "auprc"])
                es.append(np.nan_to_num(g.loc[m, "auprc_sd"]))
        if xs: ax.errorbar(xs, ys, yerr=es, fmt=st, color=col, label=lab, capsize=3, lw=1.6, ms=5.5)
    for m, lab, col, ls in [("mlp:onehot", "One-hot", C_OH, "--"),
                            ("mlp:blosum", "BLOSUM62", "#5B8FF9", ":"),
                            ("mlp:aacdpc", "AAC + DPC", C_REF, "-.")]:
        if m in g.index:
            v = g.loc[m, "auprc"]
            ax.axhline(v, color=col, ls=ls, lw=1.4)
            # nhãn đặt sát mép phải, nền trắng, nên không đè lên đường hay các điểm
            ax.annotate(f"{lab} ({v:.3f})", xy=(1, v), xycoords=("axes fraction", "data"),
                        xytext=(-4, 3), textcoords="offset points", ha="right", va="bottom",
                        fontsize=8.5, color=col,
                        bbox=dict(fc="white", ec="none", pad=1.2, alpha=0.85))
    pb = [m for m in g.index if m.endswith("#protbert")]
    for m in pb:   # ProtBert có khoảng 420 triệu tham số
        ax.scatter([420], [g.loc[m, "auprc"]], marker="*", s=140, color="#B22222", zorder=5)
        ax.annotate("ProtBert", xy=(420, g.loc[m, "auprc"]), xytext=(0, -14),
                    textcoords="offset points", ha="center", fontsize=8.5, color="#B22222")
    ax.set_xscale("log"); ax.set_xticks(list(PARAMS.values()))
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlabel("Protein language model size (million parameters, log scale)")
    ax.set_ylabel("AUPRC"); ax.set_xlim(6, 1100)
    if ax.get_legend_handles_labels()[0]: ax.legend(loc="center left", frameon=False, fontsize=9)
    _title(ax, "Peptide representation: a bigger PLM does not help 9-mers",
           "Same MLP classifier, same training rows; mean ± s.d. over seeds")
    _save(fig, f"{X['dir']['figures']}/fig2_representation.png", "fig2 representation")


# =========================================================================== #
# Fig 3 — kiến trúc (C): one-hot so với PLM
# =========================================================================== #
NICE_ARCH = {"mcnn": "mCNN", "cnn": "CNN", "bilstm": "BiLSTM",
             "xattn": "Cross-attention\nto HLA groove", "film": "FiLM\n(allele-conditioned)",
             "attn": "Transformer\nencoder",
             "ENS": "Ensemble of 3\n(mCNN + Transformer + cross-attn)"}


def fig3(X, cfg):
    S = X["main"]
    if S is None: print("   bỏ fig3: chưa có summary"); return
    d = S[S.test_set == PRIMARY].copy()
    # ưu tiên bản đo trong thí nghiệm C; mô hình nào C không có (ví dụ cnn:pseudo) thì lấy ở A
    d["pri"] = (d.exp != "C").astype(int)
    g = d.sort_values("pri").drop_duplicates("model").set_index("model")

    def val(m):
        return (float(g.loc[m, "auprc"]), float(np.nan_to_num(g.loc[m, "auprc_sd"]))) \
            if m in g.index else (np.nan, 0.0)

    rows = []
    for a in NICE_ARCH:
        oh, pl = ("ensoh:mcnn+attn+xattn", "ens:mcnn+attn+xattn") if a == "ENS" \
            else (f"{a}:pseudo", f"plm:{a}")
        (vo, eo), (vp, ep) = val(oh), val(pl)
        if np.isfinite(vo) or np.isfinite(vp): rows.append((a, vo, eo, vp, ep))
    if not rows: print("   bỏ fig3: không khớp tên kiến trúc"); return
    rows.sort(key=lambda r: np.nanmax([r[1], r[3]]))

    fig, ax = plt.subplots(figsize=(8.6, 0.85 * len(rows) + 2.0))
    y = np.arange(len(rows)); h = 0.36
    ax.barh(y - h / 2, [r[1] for r in rows], h, xerr=[r[2] for r in rows], color=C_OH,
            label="One-hot encoding", error_kw=dict(ecolor="#333", lw=1, capsize=2.5))
    ax.barh(y + h / 2, [r[3] for r in rows], h, xerr=[r[4] for r in rows], color=C_PLM,
            label="ESM-2 650M embedding", error_kw=dict(ecolor="#333", lw=1, capsize=2.5))
    for yi, r in enumerate(rows):
        for off, v, e in [(-h / 2, r[1], r[2]), (h / 2, r[3], r[4])]:
            if np.isfinite(v):
                ax.text(v + e + 0.004, yi + off, f"{v:.3f}", va="center", fontsize=8.2)
    ax.set_yticks(y); ax.set_yticklabels([NICE_ARCH[r[0]] for r in rows])
    ax.set_xlabel("AUPRC")
    allv = [v for r in rows for v in (r[1], r[3]) if np.isfinite(v)]
    ax.set_xlim(min(allv) - 0.045, max(allv) + 0.028)
    ax.legend(loc="lower right", frameon=False, fontsize=9)
    _title(ax, "Architecture matters more than the representation",
           "The PLM lifts weak architectures but adds nothing to the strongest ones")
    _save(fig, f"{X['dir']['figures']}/fig3_architecture.png", "fig3 architecture")


# =========================================================================== #
# Fig 4 — khái quát hoá (E, F, H)
# =========================================================================== #
SETS = [("conv_test|N2", "Held-out\nproteins"), ("temporal|N2", "Published\nafter T"),
        ("allele_holdout|N2", "Unseen\nalleles"), ("study_holdout|N2", "Unseen\nstudies")]


def fig4(X, cfg):
    S = X["main"]
    if S is None: print("   bỏ fig4: chưa có summary"); return
    want = ["mcnn:pseudo", "plm:mcnn", "plm:xattn"]
    cols = {"mcnn:pseudo": C_OH, "plm:mcnn": C_PLM, "plm:xattn": C_ENS}
    nice = {"mcnn:pseudo": "One-hot + mCNN", "plm:mcnn": "ESM-2 + mCNN",
            "plm:xattn": "ESM-2 + cross-attention"}
    fig, ax = plt.subplots(figsize=(8.4, 4.6))
    w = 0.26; x = np.arange(len(SETS))
    any_bar = False
    for i, m in enumerate(want):
        vals, errs = [], []
        for ts, _ in SETS:
            d = S[(S.model.isin([m, m + "@S"])) & (S.test_set == ts)]
            vals.append(float(d.auprc.iloc[0]) if len(d) else np.nan)
            errs.append(float(np.nan_to_num(d.auprc_sd.iloc[0])) if len(d) else 0)
        if np.isfinite(vals).any(): any_bar = True
        ax.bar(x + (i - 1) * w, vals, w, yerr=errs, color=cols[m], label=nice[m],
               error_kw=dict(ecolor="#333", lw=1, capsize=2.5))
        for xi, v in zip(x + (i - 1) * w, vals):
            if np.isfinite(v): ax.text(xi, v + 0.015, f"{v:.2f}", ha="center", fontsize=7.5)
    if not any_bar: print("   bỏ fig4: thiếu dữ liệu E/F/H"); plt.close(fig); return
    ch = S[S.test_set == PRIMARY].chance.mean()
    ax.axhline(ch, color=C_REF, ls="--", lw=1.2)
    ax.text(len(SETS) - 0.45, ch + 0.01, f"chance ≈ {ch:.3f}", color=C_REF, fontsize=8.5)
    ax.set_xticks(x); ax.set_xticklabels([s[1] for s in SETS])
    ax.set_ylabel("AUPRC"); ax.set_ylim(0, 1.0)
    ax.legend(frameon=False, fontsize=9, ncol=3, loc="upper right")
    _title(ax, "Performance drops on every harder evaluation",
           "Unseen-study models are retrained with those studies removed")
    _save(fig, f"{X['dir']['figures']}/fig4_generalization.png", "fig4 generalization")


# =========================================================================== #
# Fig 5 — ma trận decoy (D)
# =========================================================================== #
def fig5(X, cfg):
    S = X["decoy"]
    if S is None: print("   bỏ fig5: chưa chạy D"); return
    d = S[S.exp == "D"]
    if not len(d): print("   bỏ fig5: không có dòng D"); return
    mods = sorted(set(d.model))
    fams = sorted({m.split("@")[0] for m in mods})
    negs = ["N1", "N2", "N3"]
    lab = {"N1": "N1\n(random)", "N2": "N2\n(same protein)", "N3": "N3\n(shuffled)"}
    nice = {"mcnn:pseudo": "One-hot + mCNN", "plm:mcnn": "ESM-2 + mCNN",
            "cnn:pseudo": "One-hot + CNN", "plm:cnn": "ESM-2 + CNN"}
    vals = d.auprc.values
    lo, hi = (float(np.nanmin(vals)), float(np.nanmax(vals))) if len(vals) else (0.5, 0.9)
    pad = max(0.02, (hi - lo) * 0.1); lo, hi = lo - pad, hi + pad
    fig, axes = plt.subplots(1, len(fams), figsize=(5.1 * len(fams), 4.5), squeeze=False)
    for ax, fam in zip(axes[0], fams):
        M = np.full((3, 3), np.nan)
        for i, tr in enumerate(negs):
            for j, te in enumerate(negs):
                r = d[(d.model == f"{fam}@{tr}") & (d.test_neg == te) & (d.test_set == f"conv_test|{te}")]
                if len(r): M[i, j] = float(r.auprc.iloc[0])
        im = ax.imshow(M, cmap="YlOrRd_r", vmin=lo, vmax=hi)
        for i in range(3):
            for j in range(3):
                if np.isfinite(M[i, j]):
                    ax.text(j, i, f"{M[i,j]:.3f}", ha="center", va="center", fontsize=11,
                            color="white" if M[i, j] < lo + (hi - lo) * 0.45 else "#222")
        ax.set_xticks(range(3)); ax.set_xticklabels([lab[n] for n in negs], fontsize=8.5)
        ax.set_yticks(range(3)); ax.set_yticklabels([f"trained on {n}" for n in negs])
        ax.set_xlabel("tested on"); ax.set_title(nice.get(fam, fam), loc="left")
        fig.colorbar(im, ax=ax, fraction=0.045, label="AUPRC")
    fig.suptitle("Decoy definition changes the result: models trained on N1/N2 fail on N3",
                 x=0.012, ha="left", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    _save(fig, f"{X['dir']['figures']}/fig5_decoy_matrix.png", "fig5 decoy matrix")


# =========================================================================== #
# Fig 6 — cross-attention vào rãnh HLA
# =========================================================================== #
def fig6(X, cfg, seed=1, alleles=("HLA-A*02:01", "HLA-B*07:02")):
    fn = f"{X['run']}/attn_map_seed{seed}.csv"
    if not os.path.exists(fn): print("   bỏ fig6: chưa có bản đồ attention"); return
    A = pd.read_csv(fn)
    gc = [c for c in A.columns if c.startswith("groove_")]
    res = [c.replace("groove_", "") for c in gc]
    show = [a for a in alleles if a in set(A.allele)] or [A.allele.iloc[0]]
    fig, axes = plt.subplots(len(show), 1, figsize=(13, 3.1 * len(show)), squeeze=False)
    for ax, al in zip(axes[:, 0], show):
        M = A[A.allele == al].sort_values("pep_pos")[gc].values
        im = ax.imshow(M, aspect="auto", cmap="viridis")
        ax.set_yticks(range(9)); ax.set_yticklabels([f"P{i+1}" for i in range(9)])
        for p in (1, 8):      # P2 và P9 là anchor
            ax.axhline(p - 0.5, color="w", lw=0.8, alpha=0.6)
            ax.axhline(p + 0.5, color="w", lw=0.8, alpha=0.6)
        ax.set_xticks(range(len(res))); ax.set_xticklabels(res, rotation=90, fontsize=7)
        ax.set_title(f"{al} — attention from peptide position to HLA groove residue", loc="left")
        ax.set_xlabel("HLA groove residue (IMGT numbering)")
        ax.set_ylabel("Peptide position")
        fig.colorbar(im, ax=ax, fraction=0.025, label="attention weight")
    fig.tight_layout()
    _save(fig, f"{X['dir']['figures']}/fig6_xattn_attention.png", "fig6 cross-attention")


# =========================================================================== #
# Fig 7 — tái khám phá anchor (G)
# =========================================================================== #
def fig7(X, cfg, seed=1):
    fn = f"{X['run']}/anchor_seed{seed}.csv"
    if not os.path.exists(fn): print("   bỏ fig7: chưa có kết quả anchor"); return
    A = pd.read_csv(fn).sort_values("allele")
    ic = [c for c in A.columns if re.fullmatch(r"imp_P\d", c)]
    if not ic: print("   bỏ fig7: thiếu cột imp_P*"); return
    M = A[sorted(ic, key=lambda c: int(c[-1]))].values
    Mn = M / np.maximum(M.max(1, keepdims=True), 1e-9)      # chuẩn hoá theo từng allele
    fig, ax = plt.subplots(figsize=(7.4, 0.42 * len(A) + 2.0))
    im = ax.imshow(Mn, aspect="auto", cmap="Blues", vmin=0, vmax=1)
    ax.set_xticks(range(9)); ax.set_xticklabels([f"P{i+1}" for i in range(9)])
    ax.set_yticks(range(len(A))); ax.set_yticklabels(A.allele, fontsize=9)
    for p in (1, 8):
        ax.add_patch(plt.Rectangle((p - 0.5, -0.5), 1, len(A), fill=False,
                                   edgecolor="#D97706", lw=2))
    ok = int(A.P2_P9_in_top2.sum()) if "P2_P9_in_top2" in A else 0
    ax.set_xlabel("Peptide position")
    _title(ax, "Position importance from single-position mutation",
           f"Normalised per allele · top-2 positions are P2 and P9 for {ok}/{len(A)} alleles "
           f"(orange outline)")
    fig.colorbar(im, ax=ax, fraction=0.03, label="relative importance")
    _save(fig, f"{X['dir']['figures']}/fig7_anchor.png", "fig7 anchor")


def main(cfg=None):
    cfg = cfg or make_cfg()
    cfg.setdefault("RUN_NAME", "main"); cfg.setdefault("DECOY_RUN", "decoy")
    X = load(cfg)
    os.makedirs(X["dir"]["figures"], exist_ok=True)
    print(f"Hình ghi vào {X['dir']['figures']} (nhãn trong hình bằng tiếng Anh)")
    for f in (fig1, fig2, fig3, fig4, fig5, fig6, fig7):
        try: f(X, cfg)
        except Exception as e: print(f"   bỏ {f.__name__}: {type(e).__name__}: {str(e)[:140]}")
    print("xong")


if __name__ == "__main__":
    main()
