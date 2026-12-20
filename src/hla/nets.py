# -*- coding: utf-8 -*-
"""Kiến trúc mạng.

PeptideNet nhận peptide 9 vị trí. Đầu vào peptide là mã acid amin (H = 0, one-hot qua Embedding)
hoặc embedding PLM (n, 9, H). Allele vào theo một trong ba chế độ:
  none    mô hình không thấy allele (allele-free)
  id      embedding học theo ID allele (chỉ biết allele đã thấy khi huấn luyện)
  pseudo  pseudosequence 34 residue (allele-reliant)

Kiến trúc (kind):
  cnn     MỘT lớp Conv1d kernel 3 trên 9 vị trí, KHÔNG max-pool; flatten rồi đầu MLP
  mcnn    Conv1d kernel 1, 3, 5, 7 nối lại (cũng không max-pool)
  bilstm  mcnn rồi BiLSTM đọc theo thứ tự vị trí
  gat     graph attention trên chuỗi peptide (cạnh giữa vị trí cách nhau <= window);
          bản pseudo thêm MỘT nút allele nối với mọi vị trí (gat không có mode id)
  hgat    đồ thị dị thể: 9 nút peptide + 34 nút residue rãnh HLA; cạnh peptide-rãnh đầy đủ
          (attention tự học) hoặc theo bản đồ tiếp xúc nếu có. Chỉ có mode pseudo.
          mode id: nút allele là embedding theo ID (allele lạ không có thông tin: xem loao.py)
  gatv2   như gat nhưng attention ĐỘNG (GATv2): điểm = a . LeakyReLU(W_dst h_i + W_src h_j), nên thứ hạng
          các hàng xóm phụ thuộc nút truy vấn i (GAT gốc có attention tĩnh: thứ hạng giống nhau với mọi i)
  hgatv2  như hgat nhưng dùng attention động của GATv2
  convnext    ConvNeXt 1D: chiếu lên dm kênh, rồi các khối (depthwise Conv1d kernel 7, LayerNorm,
              MLP 1x1 mở rộng gấp 4 với GELU, layer scale, residual). Không downsample (chỉ 9 vị trí).
  convnextv2  như convnext nhưng thay layer scale bằng GRN (global response normalization) giữa
              hai lớp 1x1. Allele đi vào như cnn: nối vào cuối trước head.
"""
from __future__ import annotations

import torch
import torch.nn as nn
import torch.nn.functional as F

from .data import L

NET_KINDS = ("cnn", "mcnn", "bilstm", "gat", "hgat", "gatv2", "hgatv2", "convnext", "convnextv2",
             "gine", "vgat", "vgat1", "egat", "gtrans", "vtrans", "vcnn", "vbilstm", "vconvnext")
# gine, vgat: mạng độ dài biến thiên (src/hla/gine.py), không nằm trong PeptideNet
GRAPH_V2 = {"gatv2": "gat", "hgatv2": "hgat"}    # kind GATv2 -> kind nền (chú ý convnextv2 KHÔNG thuộc nhóm này)
ALLELE_MODES = ("none", "id", "pseudo")


class GATLayer(nn.Module):
    """Graph attention dày đặc (<= 43 nút): nút i chỉ attend các nút j có mask[i, j] = True.
    Sau attention có residual + LayerNorm + FFN. Không cần torch_geometric.
    v2=True: attention động của GATv2 (LeakyReLU áp lên tổng W_dst h_i + W_src h_j TRƯỚC khi nhân với a)."""

    def __init__(self, dm, heads, drop=0.1, v2=False, ffn_mult=2):
        super().__init__()
        assert dm % heads == 0
        self.h, self.dk, self.v2 = heads, dm // heads, v2
        self.W = nn.Linear(dm, dm, bias=False)                # nhánh nguồn j, cũng là value
        if v2:
            self.Wd = nn.Linear(dm, dm, bias=False)           # nhánh đích i
            self.a = nn.Parameter(torch.randn(heads, self.dk) * 0.1)
        else:
            self.a_src = nn.Parameter(torch.randn(heads, self.dk) * 0.1)
            self.a_dst = nn.Parameter(torch.randn(heads, self.dk) * 0.1)
        self.ln, self.ln2, self.drop = nn.LayerNorm(dm), nn.LayerNorm(dm), nn.Dropout(drop)
        self.ff = nn.Sequential(nn.Linear(dm, ffn_mult * dm), nn.ReLU(), nn.Linear(ffn_mult * dm, dm))
        self.keep, self.attn = False, None

    def forward(self, x, mask, edge_bias=None):
        B, N, _ = x.shape
        z = self.W(x).view(B, N, self.h, self.dk)
        if self.v2:
            zd = self.Wd(x).view(B, N, self.h, self.dk)
            s = F.leaky_relu(zd.unsqueeze(2) + z.unsqueeze(1), 0.2)          # (B,i,j,h,dk)
            e = torch.einsum("bijhd,hd->bhij", s, self.a)
        else:
            es = (z * self.a_src).sum(-1).permute(0, 2, 1)    # (B,h,N) nút nguồn j
            ed = (z * self.a_dst).sum(-1).permute(0, 2, 1)    # (B,h,N) nút đích i
            e = F.leaky_relu(ed.unsqueeze(-1) + es.unsqueeze(-2), 0.2)
        if edge_bias is not None:
            e = e + edge_bias                                                # (B,h,N,N) thiên lệch cạnh (vd. flank đưa vào cạnh)
        m = mask.view(1, 1, N, N) if mask.dim() == 2 else mask.unsqueeze(1)      # (N,N) chung, hoặc (B,N,N) theo mẫu
        e = e.masked_fill(~m, float("-inf"))
        al = torch.softmax(e, -1)
        if self.keep:
            self.attn = al.detach()
        out = torch.einsum("bhij,bjhd->bihd", self.drop(al), z).reshape(B, N, -1)
        x = self.ln(x + out)
        return self.ln2(x + self.ff(x))


class GRN(nn.Module):
    """Global response normalization (ConvNeXt V2) cho tensor (B, N, C): chuẩn hoá L2 theo chiều vị trí."""

    def __init__(self, dim):
        super().__init__()
        self.gamma = nn.Parameter(torch.zeros(1, 1, dim))
        self.beta = nn.Parameter(torch.zeros(1, 1, dim))

    def forward(self, x):
        gx = x.norm(p=2, dim=1, keepdim=True)
        nx = gx / (gx.mean(dim=-1, keepdim=True) + 1e-6)
        return self.gamma * (x * nx) + self.beta + x


class ConvNeXtBlock1d(nn.Module):
    """Khối ConvNeXt 1D. v2=False: layer scale (khởi tạo 1e-6); v2=True: GRN, không layer scale."""

    def __init__(self, dim, kernel=7, v2=False):
        super().__init__()
        self.dw = nn.Conv1d(dim, dim, kernel, padding=kernel // 2, groups=dim)
        self.norm = nn.LayerNorm(dim, eps=1e-6)
        self.pw1 = nn.Linear(dim, 4 * dim)
        self.grn = GRN(4 * dim) if v2 else None
        self.pw2 = nn.Linear(4 * dim, dim)
        self.gamma = None if v2 else nn.Parameter(1e-6 * torch.ones(dim))

    def forward(self, x):                                   # x: (B, N, C)
        h = self.dw(x.transpose(1, 2)).transpose(1, 2)
        h = F.gelu(self.pw1(self.norm(h)))
        if self.grn is not None:
            h = self.grn(h)
        h = self.pw2(h)
        if self.gamma is not None:
            h = self.gamma * h
        return x + h


class PeptideNet(nn.Module):
    def __init__(self, kind, H, mode, n_ids, d=32, ch=48, hid=128, heads=4, dm=64,
                 layers=3, window=2, contact=None, cnx_blocks=3, cnx_kernel=7,
                 gat_drop=0.1, ffn_mult=2, head_drop=0.2):
        super().__init__()
        if kind not in NET_KINDS or kind in ("gine", "vgat"):
            raise ValueError(f"kiến trúc lạ cho PeptideNet: {kind}")
        if mode not in ALLELE_MODES:
            raise ValueError(f"mode allele lạ: {mode}")
        base = GRAPH_V2.get(kind, kind)                           # gat | hgat cho cả bản v2
        if base == "hgat" and mode != "pseudo":
            raise ValueError("hgat chỉ có bản allele-reliant (cần các nút residue của rãnh HLA)")
        self.kind, self.base, self.mode, self.H = kind, base, mode, H
        self.inner = base in ("gat", "hgat")          # allele dùng BÊN TRONG thân, không nối vào cuối
        self.pe = nn.Linear(H, d) if H else nn.Embedding(21, d)

        if kind in ("cnn", "mcnn"):
            ks = (1, 3, 5, 7) if kind == "mcnn" else (3,)
            self.convs = nn.ModuleList([nn.Conv1d(d, ch, k, padding=k // 2) for k in ks])
            dim = len(ks) * ch * L
        elif kind in ("convnext", "convnextv2"):
            self.inp = nn.Linear(d, dm)
            self.cnx = nn.Sequential(*[ConvNeXtBlock1d(dm, cnx_kernel, v2=(kind == "convnextv2"))
                                       for _ in range(cnx_blocks)])
            self.cnx_norm = nn.LayerNorm(dm, eps=1e-6)
            dim = dm * L
        elif kind == "bilstm":
            self.convs = nn.ModuleList([nn.Conv1d(d, ch, k, padding=k // 2) for k in (1, 3, 5, 7)])
            self.lstm = nn.LSTM(4 * ch, hid // 2, batch_first=True, bidirectional=True)
            dim = hid * L
        else:
            self.inp = nn.Linear(d, dm)
            self.pos = nn.Parameter(torch.randn(1, L, dm) * 0.02)
            self.gnn = nn.ModuleList([GATLayer(dm, heads, gat_drop, v2=kind in GRAPH_V2, ffn_mult=ffn_mult)
                                      for _ in range(layers)])
            ix = torch.arange(L)
            pm = (ix[:, None] - ix[None, :]).abs() <= window          # cạnh dọc chuỗi peptide
            if base == "gat":
                N = L + (1 if mode != "none" else 0)
                m = torch.zeros(N, N, dtype=torch.bool)
                m[:L, :L] = pm
                if mode != "none":
                    m[L, :] = True
                    m[:, L] = True                                    # nút allele nối với tất cả
                if mode == "pseudo":
                    self.ae = nn.Embedding(21, d)
                    self.ag = nn.Sequential(nn.Linear(34 * d, dm), nn.ReLU())
                elif mode == "id":
                    self.ae2 = nn.Embedding(n_ids, dm)                # nút allele = embedding theo ID (tên ae2 như các mạng khác)
            else:
                N = L + 34
                m = torch.zeros(N, N, dtype=torch.bool)
                m[:L, :L] = pm
                m[L:, L:] = True
                cm = contact if contact is not None else torch.ones(L, 34, dtype=torch.bool)
                m[:L, L:] = cm
                m[L:, :L] = cm.T
                self.ae = nn.Embedding(21, dm)
                self.apos = nn.Parameter(torch.randn(1, 34, dm) * 0.02)
                self.ntype = nn.Parameter(torch.randn(2, dm) * 0.02)
            self.register_buffer("gmask", m)
            dim = dm * L

        if not self.inner:
            if mode == "pseudo":
                self.ae2 = nn.Embedding(21, d)
                self.ah = nn.Sequential(nn.Linear(34 * d, 64), nn.ReLU())
                dim += 64
            elif mode == "id":
                self.ae2 = nn.Embedding(n_ids, 32)
                dim += 32
        self.head = nn.Sequential(nn.Linear(dim, hid), nn.ReLU(), nn.Dropout(head_drop), nn.Linear(hid, 1))

    def _body(self, x, A, aid=None):
        if self.kind in ("cnn", "mcnn", "bilstm"):
            h = torch.cat([torch.relu(c(x.transpose(1, 2))) for c in self.convs], 1)
            return self.lstm(h.transpose(1, 2))[0].flatten(1) if self.kind == "bilstm" else h.flatten(1)
        if self.kind in ("convnext", "convnextv2"):
            return self.cnx_norm(self.cnx(self.inp(x))).flatten(1)
        h = self.inp(x) + self.pos                                    # (B,9,dm)
        if self.base == "gat":
            if self.mode == "pseudo":
                h = torch.cat([h, self.ag(self.ae(A.long()).flatten(1)).unsqueeze(1)], 1)
            elif self.mode == "id":
                h = torch.cat([h, self.ae2(aid).unsqueeze(1)], 1)
        else:
            g = self.ae(A.long()) + self.apos                         # (B,34,dm)
            h = torch.cat([h + self.ntype[0], g + self.ntype[1]], 1)
        for layer in self.gnn:
            h = layer(h, self.gmask)
        return h[:, :L].flatten(1)

    def forward(self, X, A, aid):
        x = self.pe(X) if self.H else self.pe(X.long())
        h = self._body(x, A, aid)
        if not self.inner:
            if self.mode == "pseudo":
                h = torch.cat([h, self.ah(self.ae2(A.long()).flatten(1))], 1)
            elif self.mode == "id":
                h = torch.cat([h, self.ae2(aid)], 1)
        return self.head(h).squeeze(1)

    def groove_attention(self, X, A):
        """hgat, hgatv2: attention (B, 9, 34) từ mỗi vị trí peptide tới các residue rãnh, lớp cuối, trung bình các head."""
        assert self.base == "hgat"
        for layer in self.gnn:
            layer.keep = True
        self.eval()
        with torch.no_grad():
            self(X, A, torch.zeros(len(A), dtype=torch.long, device=A.device))
        a = self.gnn[-1].attn.mean(1)[:, :L, L:]
        for layer in self.gnn:
            layer.keep, layer.attn = False, None
        return a


class MLP(nn.Module):
    def __init__(self, n):
        super().__init__()
        self.f = nn.Sequential(nn.Linear(n, 256), nn.ReLU(), nn.Dropout(0.2),
                               nn.Linear(256, 64), nn.ReLU(), nn.Linear(64, 1))

    def forward(self, X):
        return self.f(X).squeeze(1)
