# -*- coding: utf-8 -*-
"""Tên mô hình (Spec) và Session: huấn luyện, dự đoán, đánh giá cho MỘT seed.

Cú pháp tên:   <kind>[:opt][!free|!reliant][#plm][@train_neg]
  cnn!free              CNN trên one-hot, KHÔNG có allele
  cnn!reliant           CNN + pseudosequence
  cnn:id                CNN + embedding theo ID allele   (cũng cnn:none, cnn:pseudo)
  plm:mcnn!reliant#650M mCNN trên embedding ESM-2 650M + pseudosequence
  gatv2!reliant#blosum  GATv2 trên BLOSUM62 từng vị trí (#aac: thành phần acid amin lặp ở mọi vị trí)
  mlp:esmpos!free#150M  MLP trên ESM-2 150M theo vị trí, không allele
  mlp:blosum!reliant    MLP trên BLOSUM + one-hot pseudosequence
  lr:onehot!free        hồi quy logistic trên one-hot
  hgat!reliant          đồ thị peptide - rãnh HLA
Mô hình dùng PLM luôn mang đuôi #tag trong tên (mặc định lấy PLM chính), để kết quả của hai PLM
không bao giờ trùng khoá.
"""
from __future__ import annotations

import time
import zlib
from dataclasses import dataclass

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

from .data import L
from .features import FEAT_TAGS, NEEDS_PLM, feature_matrix, position_features
from .metrics import evaluate, threshold_p90
from .nets import MLP, NET_KINDS, PeptideNet
from .plm import PLMStore
from .results import ResultStore

AMODE = {"free": "none", "reliant": "pseudo"}


@dataclass(frozen=True)
class Spec:
    kind: str                 # cnn | mcnn | bilstm | convnext | convnextv2 | gat | gatv2 | hgat | hgatv2 | plm | mlp | lr
    opt: str = ""             # với plm: kiến trúc; với mlp, lr: biểu diễn; với kiến trúc thuần: none|id|pseudo
    amode: str = ""           # free | reliant | "" (xem net_mode)
    plm: str = ""             # tag PLM nếu mô hình dùng PLM
    neg: str = ""             # loại decoy khi huấn luyện

    @staticmethod
    def parse(name, default_plm, default_neg):
        base, _, neg = name.partition("@")
        base, _, plm = base.partition("#")
        base, _, amode = base.partition("!")
        kind, _, opt = base.partition(":")
        if amode not in ("", "free", "reliant"):
            raise ValueError(f"hậu tố allele lạ: !{amode} (trong {name})")
        if kind in NET_KINDS:
            if plm and plm not in FEAT_TAGS:
                raise ValueError(f"mạng thuần chỉ nhận #aac hoặc #blosum, muốn PLM hãy dùng plm:{kind}#{plm} (trong {name})")
            if opt and opt not in ("none", "id", "pseudo"):
                raise ValueError(f"mode allele lạ: :{opt} (trong {name})")
        elif kind == "plm":
            opt = opt or "mcnn"
            if opt not in NET_KINDS:
                raise ValueError(f"kiến trúc lạ sau plm: {opt} (trong {name})")
            plm = plm or default_plm
        elif kind in ("mlp", "lr"):
            opt = opt or "onehot"
            plm = (plm or default_plm) if opt in NEEDS_PLM else ""
        else:
            raise ValueError(f"mô hình lạ: {name}")
        return Spec(kind, opt, amode, plm, neg or default_neg)

    @property
    def net_mode(self):
        """Chế độ allele của mạng: none | id | pseudo."""
        if self.kind == "plm":
            return AMODE.get(self.amode, "pseudo")
        return AMODE.get(self.amode) or self.opt or "pseudo"

    @property
    def use_allele(self):
        return self.amode != "free"

    def name(self, default_neg):
        s = self.kind + (f":{self.opt}" if self.opt else "") + (f"!{self.amode}" if self.amode else "")
        s += f"#{self.plm}" if self.plm else ""
        return s + (f"@{self.neg}" if self.neg != default_neg else "")


@dataclass
class Trained:
    score: callable           # Dataset -> mảng điểm
    thr: float                # ngưỡng precision 0,9 trên validation
    n_train: int
    net: object = None


class Session:
    """Mọi trạng thái của MỘT lần chạy: dữ liệu, PLM, kết quả, và các mô hình đã huấn luyện cho seed hiện tại."""

    def __init__(self, cfg, data, plm: PLMStore, store: ResultStore, device, log=print):
        self.cfg, self.data, self.plm, self.store, self.dev, self.log = cfg, data, plm, store, device, log
        self.gpu = device.type == "cuda"
        self.main_plm = cfg.plm
        self.contact = None
        if cfg.contact_json:
            import json
            c = np.array(json.load(open(cfg.contact_json))["matrix"], dtype=bool)
            assert c.shape == (L, 34), f"contact_json phải là 9 x 34, đang {c.shape}"
            self.contact = torch.tensor(c)
            log(f"hgat: bản đồ tiếp xúc ({int(c.sum())} cạnh trên {L * 34})")
        self.seed, self.rng, self.TR, self.VA, self._models = None, None, None, None, {}
        self.failures = []          # (việc, lỗi) của các mô hình bị bỏ vì lỗi: runner in tóm tắt, smoke test coi là thất bại

    # ------------------------------------------------------------------ seed
    def set_seed(self, seed):
        self.seed = seed
        self.rng = np.random.default_rng(seed)
        torch.manual_seed(seed)
        self._models = {}
        self.TR, self.VA = self.data.train_val(self.cfg.train_neg, seed)
        self.log(f"\n################ seed {seed}: train {self.TR.n:,} (dương {int(self.TR.y.sum()):,}) "
                 f"| val {self.VA.n:,}")

    def spec(self, name):
        return Spec.parse(name, self.main_plm, self.cfg.train_neg)

    def canonical(self, name):
        return self.spec(name).name(self.cfg.train_neg)

    # ------------------------------------------------------------------ huấn luyện
    def make_net(self, kind, H, mode):
        c = self.cfg
        return PeptideNet(kind, H, mode, len(self.data.alleles), heads=c.heads, dm=c.dmodel,
                          layers=c.gat_layers, window=c.gat_window, contact=self.contact,
                          cnx_blocks=c.cnx_blocks, cnx_kernel=c.cnx_kernel)

    def _ins(self, d, tag=None):
        if tag in FEAT_TAGS:
            P = torch.tensor(position_features(tag, d))
        else:
            P = torch.tensor(self.plm.embed(d.pep, tag)) if tag else torch.tensor(d.P)
        return P, torch.tensor(d.A), torch.tensor(d.aid)

    def predict(self, model, ins):
        model.eval()
        n, out = len(ins[0]), []
        with torch.no_grad():
            bs = 2048 if getattr(model, "kind", "") == "hgatv2" else 8192     # tensor điểm attention (B,h,43,43,16) lớn
            for i in range(0, n, bs):
                xb = [t[i:i + bs].to(self.dev) for t in ins]
                xb = [t.float() if t.dtype == torch.float16 else t for t in xb]
                out.append(model(*xb).float().cpu().numpy())
        return np.concatenate(out)

    def fit(self, model, tr_ins, ytr, va_ins, yva):
        """Adam + BCE, EPOCHS epoch, giữ trạng thái có AUPRC validation cao nhất."""
        c = self.cfg
        model.to(self.dev)
        opt = torch.optim.Adam(model.parameters(), lr=c.lr)
        lossf = nn.BCEWithLogitsLoss()
        yt = torch.tensor(ytr, dtype=torch.float32)
        best, state, n = -1, None, len(ytr)
        for _ in range(c.epochs):
            model.train()
            perm = torch.randperm(n)
            for i in range(0, n, c.batch):
                idx = perm[i:i + c.batch]
                xb = [t[idx].to(self.dev) for t in tr_ins]
                xb = [t.float() if t.dtype == torch.float16 else t for t in xb]
                opt.zero_grad()
                lossf(model(*xb), yt[idx].to(self.dev)).backward()
                opt.step()
            ap = average_precision_score(yva, self.predict(model, va_ins))
            if ap > best:
                best, state = ap, {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
        model.load_state_dict(state)
        return model

    def _reseed(self, name):
        """Mỗi mô hình có seed khởi tạo riêng, xác định theo (seed, tên): chạy lại hay đổi thứ tự không đổi kết quả."""
        torch.manual_seed(self.seed * 1_000_003 + zlib.crc32(name.encode()) % 100_000)

    def model(self, name):
        name = self.canonical(name)
        if name in self._models:
            return self._models[name]
        sp = self.spec(name)
        t0 = time.time()
        self._reseed(name)
        if sp.neg == self.cfg.train_neg:
            TR, VA = self.TR, self.VA
        elif sp.neg == "S":       # chỉ huấn luyện trên các nghiên cứu KHÔNG bị giữ lại (thí nghiệm H)
            TR, VA = self.data.train_val(self.cfg.train_neg, self.seed, held=False)
        else:
            TR, VA = self.data.train_val(sp.neg, self.seed)
        tag = sp.plm or None

        if sp.kind in NET_KINDS and not tag:
            net = self.fit(self.make_net(sp.kind, 0, sp.net_mode), self._ins(TR), TR.y, self._ins(VA), VA.y)
            score = lambda d, m=net: self.predict(m, self._ins(d))
        elif sp.kind == "plm" or sp.kind in NET_KINDS:        # đầu vào theo vị trí: embedding PLM, hoặc #aac / #blosum
            arch = sp.opt if sp.kind == "plm" else sp.kind
            Et, Ev = self._ins(TR, tag), self._ins(VA, tag)
            net = self.fit(self.make_net(arch, Et[0].shape[-1], sp.net_mode), Et, TR.y, Ev, VA.y)
            del Et, Ev
            score = lambda d, m=net, t=tag: self.predict(m, self._ins(d, t))
        elif sp.kind == "mlp":
            F = lambda d: torch.tensor(feature_matrix(sp.opt, d, sp.use_allele, self.plm.embed, tag))
            Xt, Xv = F(TR), F(VA)
            net = self.fit(MLP(Xt.shape[1]), (Xt,), TR.y, (Xv,), VA.y)
            score = lambda d, m=net: self.predict(m, (F(d),))
        elif sp.kind == "lr":
            idx = self.rng.choice(TR.n, min(self.cfg.sklearn_rows, TR.n), replace=False)
            F = lambda d: feature_matrix(sp.opt, d, sp.use_allele, self.plm.embed, tag).astype(np.float32)
            net = LogisticRegression(max_iter=300).fit(F(TR.sub(idx)), TR.y[idx])
            score = lambda d, m=net: m.decision_function(F(d))
        self._models[name] = Trained(score, threshold_p90(VA.y, score(VA)), TR.n, net)
        self.log(f"   huấn luyện {name} xong ({time.time() - t0:.0f}s, {TR.n:,} hàng)")
        return self._models[name]

    # ------------------------------------------------------------------ đánh giá
    def record(self, exp, name, test_set, test_neg, n_train, plm, **metrics):
        sp = self.spec(name)
        self.store.add(dict(exp=exp, model=self.canonical(name), test_set=test_set, test_neg=test_neg,
                            train_neg=sp.neg, n_train=n_train, plm=plm, seed=self.seed, **metrics))

    def evaluate(self, exp, name, split, neg, per_allele=False):
        """Đánh giá một mô hình trên một tập test: dòng tổng, và (nếu per_allele) mỗi allele đủ dương."""
        name = self.canonical(name)
        d = self.data.test_set(split, neg)
        if d.n == 0 or d.y.sum() < 10:
            self.log(f"   bỏ {split}/{neg}: không đủ dương")
            return
        todo = [(f"{split}|{neg}", None)]
        if per_allele:
            for a in sorted(set(d.al[d.y == 1])):
                if (d.y[d.al == a] == 1).sum() >= self.cfg.min_per_allele_test:
                    todo.append((f"{split}:{a}|{neg}", a))
        todo = [t for t in todo if not self.store.has(exp, name, t[0], self.seed)]
        if not todo:
            return
        m = self.model(name)
        s_all = m.score(d)
        sp = self.spec(name)
        for label, a in todo:
            mask = np.ones(d.n, bool) if a is None else (d.al == a)
            dd = d.sub(mask)
            if len(set(dd.y)) < 2:
                continue
            self.record(exp, name, label, neg, m.n_train, sp.plm,
                        **evaluate(dd.y, s_all[mask], pd.factorize(dd.pep)[0], self.rng, self.cfg.n_boot, m.thr))
        r = self.store.find(exp, name, f"{split}|{neg}", self.seed)
        if r:
            self.log(f"   [seed {self.seed}] {exp} {name:<26} {split:<15} neg={neg}  "
                     f"AUPRC={r['auprc']:.3f} [{r['auprc_lo']:.3f}-{r['auprc_hi']:.3f}] "
                     f"(chance {r['chance_auprc']:.3f})  rec@P0.9={r['rec90']:.3f}  AUROC={r['auroc']:.3f}")
