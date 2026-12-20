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

import re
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
from .gine import VAR_KINDS, VarGraphNet
from .metrics import evaluate, threshold_f1, threshold_p90
from .nets import MLP, NET_KINDS, PeptideNet
from .plm import PLMStore
from .results import ResultStore

AMODE = {"free": "none", "reliant": "pseudo", "id": "id"}
# Siêu tham số theo từng mô hình, viết trong tên sau '~': plm:gatv2!reliant#esmc600m~layers=2,dmodel=128
HP_NET = {"layers": "layers", "heads": "heads", "dmodel": "dm", "window": "window", "gat_dropout": "gat_drop",
          "ffn_mult": "ffn_mult", "head_hidden": "hid", "head_dropout": "head_drop", "embed_dim": "d"}
HP_TRAIN = ("lr", "batch", "epochs", "weight_decay")
HP_VAR = ("flank", "edge", "eflank")        # chỉ cho gine / vgat / vgat1 / egat (src/hla/gine.py)
HP_KEYS = set(HP_NET) | set(HP_TRAIN) | set(HP_VAR)


def _hp_value(v):
    try:
        return int(v)
    except ValueError:
        return float(v)


@dataclass(frozen=True)
class Spec:
    kind: str                 # cnn | mcnn | bilstm | convnext | convnextv2 | gat | gatv2 | hgat | hgatv2 | plm | mlp | lr
    opt: str = ""             # với plm: kiến trúc; với mlp, lr: biểu diễn; với kiến trúc thuần: none|id|pseudo
    amode: str = ""           # free | reliant | "" (xem net_mode)
    plm: str = ""             # tag PLM nếu mô hình dùng PLM
    neg: str = ""             # loại decoy khi huấn luyện
    hp: tuple = ()            # siêu tham số riêng của mô hình: ((khoá, giá trị), ...) đã sắp xếp

    @staticmethod
    def parse(name, default_plm, default_neg):
        base, _, neg = name.partition("@")
        base, _, hps = base.partition("~")
        base, _, plm = base.partition("#")
        base, _, amode = base.partition("!")
        kind, _, opt = base.partition(":")
        hp = ()
        if hps:
            try:
                hp = tuple(sorted((k, _hp_value(v)) for k, v in (kv.split("=") for kv in hps.split(","))))
            except ValueError:
                raise ValueError(f"siêu tham số sai cú pháp sau '~': {hps} (đúng: k=v,k=v; trong {name})") from None
            bad = [k for k, _ in hp if k not in HP_KEYS]
            if bad:
                raise ValueError(f"siêu tham số lạ {bad} (trong {name}); hợp lệ: {sorted(HP_KEYS)}")
        if amode not in ("", "free", "reliant", "id"):
            raise ValueError(f"hậu tố allele lạ: !{amode} (trong {name})")
        if kind in NET_KINDS:
            if plm and plm not in FEAT_TAGS and not (plm == "ctx" and kind in VAR_KINDS):
                raise ValueError(f"mạng thuần chỉ nhận #aac hoặc #blosum (gine/vgat: #ctx), muốn PLM hãy dùng plm:{kind}#{plm} (trong {name})")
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
            if amode == "id":
                raise ValueError(f"{kind} không có chế độ id (trong {name})")
        else:
            raise ValueError(f"mô hình lạ: {name}")
        if hp and kind in ("mlp", "lr"):
            raise ValueError(f"siêu tham số '~' chỉ dùng cho mạng, không dùng cho {kind} (trong {name})")
        return Spec(kind, opt, amode, plm, neg or default_neg, hp)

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
        s += "~" + ",".join(f"{k}={v}" for k, v in self.hp) if self.hp else ""
        return s + (f"@{self.neg}" if self.neg != default_neg else "")


@dataclass
class Trained:
    score: callable           # Dataset -> mảng điểm
    thr: float                # ngưỡng precision 0,9 trên validation
    n_train: int
    net: object = None
    thr_f1: float = float("nan")      # ngưỡng F1 lớn nhất trên validation
    val_auprc: float = float("nan")       # AUPRC validation ở epoch tốt nhất (mạng); dùng để chọn siêu tham số
    n_params: int = 0
    train_sec: float = 0.0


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
        self._ctx = None            # tensor embedding ngữ cảnh protein trên thiết bị, tạo một lần cho mọi mô hình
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
    def _ctx_tensor(self):
        if self._ctx is None:
            if not self.cfg.ctx_dir:
                raise ValueError("mô hình '#ctx' cần ctx_dir (scripts/build_ctx.py và embed_proteins.py)")
            arr = self.data.ctx_array()
            self.log(f"   nạp embedding ngữ cảnh protein {arr.shape} ({arr.nbytes / 1e9:.2f} GB) lên {self.dev}")
            self._ctx = torch.from_numpy(np.ascontiguousarray(arr)).to(self.dev)
        return self._ctx

    def make_net(self, kind, H, mode, hp=None, ctx=False):
        """hp: dict siêu tham số ghi đè Config (khoá trong HP_NET), thường lấy từ Spec.hp."""
        c, hp = self.cfg, dict(hp or {})
        kw = dict(heads=c.heads, dm=c.dmodel, layers=c.gat_layers, window=c.gat_window, gat_drop=c.gat_dropout,
                  ffn_mult=c.ffn_mult, hid=c.head_hidden, head_drop=c.head_dropout, d=c.embed_dim)
        kw.update({HP_NET[k]: v for k, v in hp.items() if k in HP_NET})
        if kw["dm"] % kw["heads"]:
            raise ValueError(f"dmodel {kw['dm']} không chia hết cho heads {kw['heads']}")
        if kind in VAR_KINDS:
            net = VarGraphNet(kind, mode, flank=hp.get("flank", 0), edge=hp.get("edge", 1), eflank=hp.get("eflank", 0),
                              dm=kw["dm"], layers=kw["layers"], heads=kw["heads"], hid=kw["hid"],
                              head_drop=kw["head_drop"], gat_drop=kw["gat_drop"], ffn_mult=kw["ffn_mult"],
                              ctx=ctx, ctx_dim=(self._ctx_tensor().shape[1] if ctx else 128))
            if ctx:
                net.ctx_table = self._ctx_tensor()
            return net
        if hp.keys() & set(HP_VAR):
            raise ValueError(f"siêu tham số {sorted(hp.keys() & set(HP_VAR))} chỉ dùng cho {VAR_KINDS}, không dùng cho {kind}")
        return PeptideNet(kind, H, mode, len(self.data.alleles), contact=self.contact,
                          cnx_blocks=c.cnx_blocks, cnx_kernel=c.cnx_kernel, **kw)

    def train_net(self, sp, trn, van):
        """Huấn luyện mạng theo Spec (mạng thuần, mạng + #aac/#blosum, hoặc plm:<arch>) trên (trn, van).
        Trả (net, tag): tag = tag đầu vào theo vị trí (PLM / aac / blosum) hoặc None; dùng self._ins(d, tag) để dự đoán."""
        tag = sp.plm or None
        hp = dict(sp.hp)
        if tag == "ctx":                                          # gine / vgat + ESM C theo chuỗi protein: đầu vào (P, A, S)
            Et, Ev = self._ins(trn, "ctx"), self._ins(van, "ctx")
            return self.fit(self.make_net(sp.kind, 0, sp.net_mode, hp, ctx=True), Et, trn.y, Ev, van.y, hp), tag
        if sp.kind in NET_KINDS and not tag:
            arch, H, Et, Ev = sp.kind, 0, self._ins(trn), self._ins(van)
        else:                                                     # đầu vào theo vị trí: embedding PLM, hoặc #aac / #blosum
            arch = sp.opt if sp.kind == "plm" else sp.kind
            Et, Ev = self._ins(trn, tag), self._ins(van, tag)
            H = Et[0].shape[-1]
        net = self.fit(self.make_net(arch, H, sp.net_mode, hp), Et, trn.y, Ev, van.y, hp)
        return net, tag

    def _ins(self, d, tag=None):
        if tag == "ctx":
            assert d.S is not None, "dữ liệu không có chỉ số ctx: đặt cfg.ctx_dir"
            return torch.tensor(d.P), torch.tensor(d.A), torch.tensor(d.S)
        if tag in FEAT_TAGS:
            P = torch.tensor(position_features(tag, d))
        else:
            P = torch.tensor(self.plm.embed(d.pep, tag)) if tag else torch.tensor(d.P)
        return P, torch.tensor(d.A), torch.tensor(d.aid)

    def predict(self, model, ins):
        model.eval()
        n, out = len(ins[0]), []
        with torch.no_grad():
            bs = 2048 if getattr(model, "kind", "") in ("hgatv2", "gine", "vgat", "vgat1", "egat", "gtrans", "vtrans") else 8192     # tensor attention / cạnh (B,N,N,dm) lớn
            for i in range(0, n, bs):
                xb = [t[i:i + bs].to(self.dev) for t in ins]
                xb = [t.float() if t.dtype == torch.float16 else t for t in xb]
                out.append(model(*xb).float().cpu().numpy())
        return np.concatenate(out)

    def fit(self, model, tr_ins, ytr, va_ins, yva, hp=None):
        """Adam + BCE, EPOCHS epoch, giữ trạng thái có AUPRC validation cao nhất (ghi vào model.val_auprc).
        hp: dict ghi đè lr, batch, epochs, weight_decay của Config."""
        c, hp = self.cfg, dict(hp or {})
        lr, bs, epochs, wd = hp.get("lr", c.lr), int(hp.get("batch", c.batch)), int(hp.get("epochs", c.epochs)), \
            hp.get("weight_decay", c.weight_decay)
        model.to(self.dev)
        opt = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=wd)
        lossf = nn.BCEWithLogitsLoss()
        yt = torch.tensor(ytr, dtype=torch.float32)
        best, state, n = -1, None, len(ytr)
        model.val_history = []
        for epoch in range(1, epochs + 1):
            model.train()
            perm = torch.randperm(n)
            for i in range(0, n, bs):
                idx = perm[i:i + bs]
                xb = [t[idx].to(self.dev) for t in tr_ins]
                xb = [t.float() if t.dtype == torch.float16 else t for t in xb]
                opt.zero_grad()
                lossf(model(*xb), yt[idx].to(self.dev)).backward()
                opt.step()
            ap = average_precision_score(yva, self.predict(model, va_ins))
            model.val_history.append(float(ap))
            if ap > best:
                best, state = ap, {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
                model.best_epoch = epoch
        model.load_state_dict(state)
        model.val_auprc = float(best)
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
        elif re.fullmatch(r"r\d+(N[123])*", sp.neg):   # @r5 = 1:5 trộn N1+N2+N3; @r5N2 = 1:5 chỉ N2 (thí nghiệm R)
            m = re.fullmatch(r"r(\d+)((?:N[123])*)", sp.neg)
            types = re.findall(r"N[123]", m.group(2)) or ["N1", "N2", "N3"]
            va_neg = types[0] if len(types) == 1 else self.cfg.train_neg
            VA = self.VA if va_neg == self.cfg.train_neg else self.data.train_val(va_neg, self.seed)[1]
            TR = self.data.train_ratio(int(m.group(1)), types, self.seed)
        else:
            TR, VA = self.data.train_val(sp.neg, self.seed)
        tag = sp.plm or None

        if sp.kind in NET_KINDS or sp.kind == "plm":
            net, tag = self.train_net(sp, TR, VA)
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
        sec = time.time() - t0
        sv = score(VA)
        self._models[name] = Trained(score, threshold_p90(VA.y, sv), TR.n, net, thr_f1=threshold_f1(VA.y, sv),
                                     val_auprc=getattr(net, "val_auprc", float("nan")),
                                     n_params=sum(p.numel() for p in net.parameters()) if hasattr(net, "parameters") else 0,
                                     train_sec=sec)
        self.log(f"   huấn luyện {name} xong ({sec:.0f}s, {TR.n:,} hàng)")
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
            self.record(exp, name, label, neg, m.n_train, sp.plm, val_auprc=m.val_auprc, n_params=m.n_params,
                        train_sec=round(m.train_sec, 1),
                        **evaluate(dd.y, s_all[mask], pd.factorize(dd.pep)[0], self.rng, self.cfg.n_boot, m.thr, m.thr_f1))
        r = self.store.find(exp, name, f"{split}|{neg}", self.seed)
        if r:
            self.log(f"   [seed {self.seed}] {exp} {name:<26} {split:<15} neg={neg}  "
                     f"AUPRC={r['auprc']:.3f} [{r['auprc_lo']:.3f}-{r['auprc_hi']:.3f}] "
                     f"(chance {r['chance_auprc']:.3f})  rec@P0.9={r['rec90']:.3f}  AUROC={r['auroc']:.3f}")
