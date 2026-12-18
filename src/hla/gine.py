# -*- coding: utf-8 -*-
"""Mạng đồ thị độ dài biến thiên (8-11 aa), allele-free, tuỳ chọn flank.

VarGraphNet nhận X (B, 22) theo bố cục của data.encode_var (core 11, flank N 5, flank C 5, độ dài) và dựng một đồ thị
cho từng peptide:
  nút   các vị trí core hợp lệ (i < độ dài), các nút flank (chỉ khi flank=1 và có residue), một nút toàn cục
  cạnh  core-core đầy đủ; core-flank hai chiều; không có cạnh flank-flank; nút toàn cục nối với mọi nút hợp lệ
  nút   embedding acid amin + MÃ VỊ TRÍ KÉP: vị trí tính từ đầu N (i) và từ đầu C (độ dài - 1 - i). Hai mã này khác
        nhau theo độ dài: neo ở P2 (đầu N) và PΩ (đầu C) dịch chỗ khi peptide dài ra, mã kép giữ cả hai.
  cạnh  (chỉ gine) đặc trưng = embedding của (loại nút nguồn, loại nút đích, hiệu vị trí có dấu trong protein)
kind:
  gine  Graph Isomorphism Network with Edge features: h_i' = LN(h_i + MLP((1+eps) h_i + sum_j ReLU(h_j + e_ij)))
        cộng tổng (không chia cho bậc) nên số hàng xóm (tức độ dài) đi vào biểu diễn; chuẩn hoá bằng LayerNorm sau mỗi lớp
  vgat  GATv2 (attention động) trên CÙNG đồ thị, KHÔNG có đặc trưng cạnh: đối chứng để tách ảnh hưởng của "cộng tổng + cạnh"
        khỏi ảnh hưởng của đồ thị
Siêu tham số riêng (viết sau '~'): flank=0|1 (mặc định 0), edge=0|1 (chỉ gine; 0 = bỏ đặc trưng cạnh, mặc định 1).
Chỉ chạy được ở chế độ !free (mô hình không thấy allele).
"""
from __future__ import annotations

import torch
import torch.nn as nn
import torch.nn.functional as F

from .data import LMAX, NFL, PAD
from .nets import GATLayer

VAR_KINDS = ("gine", "vgat", "egat")
N_NODES = LMAX + 2 * NFL + 1          # 22: 11 core, 5 flank N, 5 flank C, 1 toàn cục
N_OFF = 33                            # hiệu vị trí kẹp vào [-16, 16]


class GINELayer(nn.Module):
    def __init__(self, dm, ffn_mult=2, drop=0.1):
        super().__init__()
        self.eps = nn.Parameter(torch.zeros(1))
        self.edge = nn.Embedding(16 * N_OFF, dm)             # (loại nguồn x loại đích) x hiệu vị trí
        self.mlp = nn.Sequential(nn.Linear(dm, ffn_mult * dm), nn.ReLU(), nn.Dropout(drop), nn.Linear(ffn_mult * dm, dm))
        self.ln = nn.LayerNorm(dm)

    def forward(self, h, adj, eidx):
        e = self.edge(eidx)                                  # (B, i, j, dm)
        m = F.relu(h.unsqueeze(1) + e)                       # nút nguồn j: h[:, None, j, :]
        agg = torch.einsum("bij,bijd->bid", adj.to(m.dtype), m)
        return self.ln(h + self.mlp((1 + self.eps) * h + agg))


class EGATLayer(nn.Module):
    """Edge-Aware GATv2: giống GATLayer(v2=True) nhưng đưa đặc trưng cạnh e_ij (loại nút + hiệu vị trí)
    vào cả điểm attention (W_d h_i + W_s h_j + e_ij) lẫn giá trị thông điệp (W_s h_j + e_v_ij)."""

    def __init__(self, dm, heads, drop=0.1, ffn_mult=2):
        super().__init__()
        assert dm % heads == 0
        self.h, self.dk = heads, dm // heads
        self.W = nn.Linear(dm, dm, bias=False)
        self.Wd = nn.Linear(dm, dm, bias=False)
        self.edge = nn.Embedding(16 * N_OFF, dm)
        self.edge_v = nn.Embedding(16 * N_OFF, dm)
        nn.init.normal_(self.edge.weight, std=0.02)
        nn.init.normal_(self.edge_v.weight, std=0.02)
        self.a = nn.Parameter(torch.randn(heads, self.dk) * 0.1)
        self.ln, self.ln2, self.drop = nn.LayerNorm(dm), nn.LayerNorm(dm), nn.Dropout(drop)
        self.ff = nn.Sequential(nn.Linear(dm, ffn_mult * dm), nn.ReLU(), nn.Linear(ffn_mult * dm, dm))

    def forward(self, x, mask, eidx):
        B, N, _ = x.shape
        z = self.W(x).view(B, N, self.h, self.dk)
        zd = self.Wd(x).view(B, N, self.h, self.dk)
        ek = self.edge(eidx).view(B, N, N, self.h, self.dk)
        ev = self.edge_v(eidx).view(B, N, N, self.h, self.dk)
        s = F.leaky_relu(zd.unsqueeze(2) + z.unsqueeze(1) + ek, 0.2)
        e = torch.einsum("bijhd,hd->bhij", s, self.a)
        m = mask.view(1, 1, N, N) if mask.dim() == 2 else mask.unsqueeze(1)
        al = self.drop(torch.softmax(e.masked_fill(~m, float("-inf")), -1))
        out = torch.einsum("bhij,bijhd->bihd", al, z.unsqueeze(1) + ev).reshape(B, N, -1)
        x = self.ln(x + out)
        return self.ln2(x + self.ff(x))


class VarGraphNet(nn.Module):
    def __init__(self, kind, mode, flank=0, edge=1, dm=64, layers=3, heads=4, hid=128, head_drop=0.2, gat_drop=0.1, ffn_mult=2,
                 ctx=False, ctx_dim=128):
        super().__init__()
        if kind not in VAR_KINDS:
            raise ValueError(f"kiến trúc độ dài biến thiên lạ: {kind}")
        if mode != "none":
            raise ValueError(f"{kind} chỉ có bản allele-free: dùng !free (nhận '{mode}')")
        self.kind, self.base, self.mode, self.H = kind, kind, mode, 0
        self.flank, self.edge_on = int(flank), int(edge)
        self.aa = nn.Embedding(PAD + 1, dm)
        self.pn = nn.Embedding(LMAX, dm)                      # vị trí từ đầu N
        self.pc = nn.Embedding(LMAX, dm)                      # vị trí từ đầu C
        self.pf = nn.Embedding(2 * NFL, dm)                   # vị trí của nút flank
        self.glob = nn.Parameter(torch.randn(dm) * 0.02)
        self.glen = nn.Embedding(LMAX + 1, dm)                # độ dài vào nút toàn cục
        self.use_ctx = bool(ctx)
        if self.use_ctx:                                      # ESM C đóng băng theo chuỗi protein, hợp nhất bằng cổng với embedding học được
            self.cp = nn.Sequential(nn.LayerNorm(ctx_dim), nn.Linear(ctx_dim, dm))
            self.cg = nn.Linear(2 * dm, dm)
        self.ctx_table = None                                 # tensor (R, ctx_dim) trên thiết bị, gán từ ngoài (dùng chung giữa các mô hình)
        if kind == "gine":
            self.layers = nn.ModuleList([GINELayer(dm, ffn_mult, gat_drop) for _ in range(layers)])
        elif kind == "egat":
            if dm % heads:
                raise ValueError(f"dmodel {dm} không chia hết cho heads {heads}")
            self.layers = nn.ModuleList([EGATLayer(dm, heads, gat_drop, ffn_mult=ffn_mult) for _ in range(layers)])
        else:
            if dm % heads:
                raise ValueError(f"dmodel {dm} không chia hết cho heads {heads}")
            self.layers = nn.ModuleList([GATLayer(dm, heads, gat_drop, v2=True, ffn_mult=ffn_mult) for _ in range(layers)])
        self.head = nn.Sequential(nn.Linear(4 * dm, hid), nn.ReLU(), nn.Dropout(head_drop), nn.Linear(hid, 1))

        t = torch.tensor([0] * LMAX + [1] * NFL + [2] * NFL + [3])           # loại nút
        self.register_buffer("tvec", t)
        self.register_buffer("tpair", (t[:, None] * 4 + t[None, :]) * N_OFF)
        st = torch.zeros(N_NODES, N_NODES, dtype=torch.bool)                 # cấu trúc cạnh (chưa mặt nạ hợp lệ)
        st[:LMAX, :LMAX] = True
        st[:LMAX, LMAX:-1] = True
        st[LMAX:-1, :LMAX] = True
        st[-1, :] = True
        st[:, -1] = True
        st.fill_diagonal_(False)
        self.register_buffer("struct", st)
        self.register_buffer("eye", torch.eye(N_NODES, dtype=torch.bool))

    def forward(self, X, A=None, aid=None):
        X = X.long()
        B, dev = X.shape[0], X.device
        ln = X[:, -1].clamp(1, LMAX)
        ar = torch.arange(LMAX, device=dev)
        codes = X[:, :LMAX + 2 * NFL]                                         # core + flank N + flank C
        h = self.aa(codes)
        posC = self.pc((ln[:, None] - 1 - ar[None]).clamp(min=0))
        h = h + torch.cat([self.pn(ar)[None] + posC, self.pf(torch.arange(2 * NFL, device=dev))[None].expand(B, -1, -1)], 1)
        g = (self.glob[None] + self.glen(ln))[:, None]
        valid = torch.cat([ar[None] < ln[:, None],
                           (codes[:, LMAX:] != PAD) & bool(self.flank),
                           torch.ones(B, 1, dtype=torch.bool, device=dev)], 1)             # (B, 22)
        if self.use_ctx:
            S = aid                                                           # (B,) chỉ số residue đầu peptide trong mảng ctx
            s5 = torch.arange(NFL, device=dev)
            idx = torch.cat([S[:, None] + ar[None], S[:, None] - NFL + s5[None], S[:, None] + ln[:, None] + s5[None]], 1)   # core, flank N, flank C
            idx = torch.where(valid[:, :-1], idx, torch.zeros_like(idx)).clamp(min=0)
            p = self.cp(self.ctx_table[idx].float())                          # (B, 21, dm)
            h = h + torch.sigmoid(self.cg(torch.cat([h, p], -1))) * p
        h = torch.cat([h, g], 1)                                              # (B, 22, dm)
        adj = valid[:, :, None] & valid[:, None, :] & self.struct[None]
        h = h * valid.unsqueeze(-1)

        if self.kind in ("gine", "egat"):
            if self.edge_on:
                s = torch.arange(NFL, device=dev)
                coord = torch.cat([ar[None].expand(B, -1), (s - NFL)[None].expand(B, -1),
                                   ln[:, None] + s[None], torch.zeros(B, 1, dtype=torch.long, device=dev)], 1)    # vị trí trong protein
                r = (coord[:, :, None] - coord[:, None, :]).clamp(-16, 16) + 16
                eidx = self.tpair[None] + r
            else:
                eidx = torch.zeros(B, N_NODES, N_NODES, dtype=torch.long, device=dev)
            if self.kind == "gine":
                for layer in self.layers:
                    h = layer(h, adj, eidx) * valid.unsqueeze(-1)
            else:
                mask = adj | self.eye[None]                                   # EGAT cần tự nối để hàng không rỗng
                for layer in self.layers:
                    h = layer(h, mask, eidx) * valid.unsqueeze(-1)
        else:
            mask = adj | self.eye[None]                                       # GATv2 cần tự nối để hàng không rỗng
            for layer in self.layers:
                h = layer(h, mask) * valid.unsqueeze(-1)

        mean = (h[:, :LMAX]).sum(1) / ln[:, None].to(h.dtype)                 # nút core không hợp lệ đã bằng 0
        last = h[torch.arange(B, device=dev), ln - 1]
        return self.head(torch.cat([h[:, -1], mean, h[:, 1], last], -1)).squeeze(1)
