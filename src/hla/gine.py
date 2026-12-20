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

VAR_KINDS = ("gine", "vgat", "vgat1", "egat", "gtrans", "vtrans", "vcnn", "vbilstm", "vconvnext")
SEQ_KINDS = ("vcnn", "vbilstm", "vconvnext")
N_NODES = LMAX + 2 * NFL + 1          # 22: 11 core, 5 flank N, 5 flank C, 1 toàn cục
N_OFF = 33                            # hiệu vị trí kẹp vào [-16, 16]


class GINELayer(nn.Module):
    def __init__(self, dm, ffn_mult=2, drop=0.1):
        super().__init__()
        self.eps = nn.Parameter(torch.zeros(1))
        self.edge = nn.Embedding(16 * N_OFF, dm)             # (loại nguồn x loại đích) x hiệu vị trí
        self.mlp = nn.Sequential(nn.Linear(dm, ffn_mult * dm), nn.ReLU(), nn.Dropout(drop), nn.Linear(ffn_mult * dm, dm))
        self.ln = nn.LayerNorm(dm)

    def forward(self, h, adj, eidx, ef=None):
        e = self.edge(eidx)                                  # (B, i, j, dm)
        if ef is not None:
            e = e + ef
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

    def forward(self, x, mask, eidx, ef=None):
        B, N, _ = x.shape
        z = self.W(x).view(B, N, self.h, self.dk)
        zd = self.Wd(x).view(B, N, self.h, self.dk)
        ek = self.edge(eidx)
        ev = self.edge_v(eidx)
        if ef is not None:
            ek = ek + ef
            ev = ev + ef
        ek = ek.view(B, N, N, self.h, self.dk)
        ev = ev.view(B, N, N, self.h, self.dk)
        s = F.leaky_relu(zd.unsqueeze(2) + z.unsqueeze(1) + ek, 0.2)
        e = torch.einsum("bijhd,hd->bhij", s, self.a)
        m = mask.view(1, 1, N, N) if mask.dim() == 2 else mask.unsqueeze(1)
        al = self.drop(torch.softmax(e.masked_fill(~m, float("-inf")), -1))
        out = torch.einsum("bhij,bijhd->bihd", al, z.unsqueeze(1) + ev).reshape(B, N, -1)
        x = self.ln(x + out)
        return self.ln2(x + self.ff(x))


class GraphTransformerLayer(nn.Module):
    """Graph Transformer (TransformerConv): scaled dot-product QKV attention with edge embeddings
    in both key and value paths (direct dot-product rival to EGAT)."""

    def __init__(self, dm, heads, drop=0.1, ffn_mult=2):
        super().__init__()
        assert dm % heads == 0
        self.h, self.dk = heads, dm // heads
        self.scale = self.dk ** -0.5
        self.Wq = nn.Linear(dm, dm, bias=False)
        self.Wk = nn.Linear(dm, dm, bias=False)
        self.Wv = nn.Linear(dm, dm, bias=False)
        self.Wo = nn.Linear(dm, dm, bias=False)
        self.edge_k = nn.Embedding(16 * N_OFF, dm)
        self.edge_v = nn.Embedding(16 * N_OFF, dm)
        nn.init.normal_(self.edge_k.weight, std=0.02)
        nn.init.normal_(self.edge_v.weight, std=0.02)
        self.ln, self.ln2, self.drop = nn.LayerNorm(dm), nn.LayerNorm(dm), nn.Dropout(drop)
        self.ff = nn.Sequential(nn.Linear(dm, ffn_mult * dm), nn.GELU(), nn.Dropout(drop), nn.Linear(ffn_mult * dm, dm))

    def forward(self, x, mask, eidx, ef=None):
        B, N, _ = x.shape
        q = self.Wq(x).view(B, N, self.h, self.dk)
        k = self.Wk(x).view(B, N, self.h, self.dk)
        v = self.Wv(x).view(B, N, self.h, self.dk)
        ek = self.edge_k(eidx)
        ev = self.edge_v(eidx)
        if ef is not None:
            ek = ek + ef
            ev = ev + ef
        ek = ek.view(B, N, N, self.h, self.dk)
        ev = ev.view(B, N, N, self.h, self.dk)
        scores = (q.unsqueeze(2) * (k.unsqueeze(1) + ek)).sum(-1).permute(0, 3, 1, 2) * self.scale
        m = mask.view(1, 1, N, N) if mask.dim() == 2 else mask.unsqueeze(1)
        al = self.drop(torch.softmax(scores.masked_fill(~m, float("-inf")), -1))
        out = torch.einsum("bhij,bijhd->bihd", al, v.unsqueeze(1) + ev).reshape(B, N, -1)
        x = self.ln(x + self.Wo(out))
        return self.ln2(x + self.ff(x))


class TransformerEncLayer(nn.Module):
    """Standard Transformer Encoder layer (scaled dot-product self-attention, optional edge_bias)."""

    def __init__(self, dm, heads, drop=0.1, ffn_mult=2):
        super().__init__()
        assert dm % heads == 0
        self.h, self.dk = heads, dm // heads
        self.scale = self.dk ** -0.5
        self.qkv = nn.Linear(dm, 3 * dm, bias=False)
        self.proj = nn.Linear(dm, dm, bias=False)
        self.ln, self.ln2, self.drop = nn.LayerNorm(dm), nn.LayerNorm(dm), nn.Dropout(drop)
        self.ff = nn.Sequential(nn.Linear(dm, ffn_mult * dm), nn.GELU(), nn.Dropout(drop), nn.Linear(ffn_mult * dm, dm))

    def forward(self, x, mask, edge_bias=None):
        B, N, _ = x.shape
        q, k, v = self.qkv(x).chunk(3, dim=-1)
        q = q.view(B, N, self.h, self.dk).transpose(1, 2)
        k = k.view(B, N, self.h, self.dk).transpose(1, 2)
        v = v.view(B, N, self.h, self.dk).transpose(1, 2)
        scores = (q @ k.transpose(-2, -1)) * self.scale
        if edge_bias is not None:
            scores = scores + edge_bias
        m = mask.view(1, 1, N, N) if mask.dim() == 2 else mask.unsqueeze(1)
        al = self.drop(torch.softmax(scores.masked_fill(~m, float("-inf")), -1))
        out = (al @ v).transpose(1, 2).reshape(B, N, -1)
        x = self.ln(x + self.proj(out))
        return self.ln2(x + self.ff(x))


class VarCNNBlock(nn.Module):
    """Masked multi-kernel 1D CNN block (k=3,5,7) for variable-length 8-11-mers."""

    def __init__(self, dm, drop=0.1):
        super().__init__()
        self.c3 = nn.Conv1d(dm, dm, 3, padding=1)
        self.c5 = nn.Conv1d(dm, dm, 5, padding=2)
        self.c7 = nn.Conv1d(dm, dm, 7, padding=3)
        self.proj = nn.Linear(3 * dm, dm)
        self.ln = nn.LayerNorm(dm)
        self.drop = nn.Dropout(drop)

    def forward(self, x, m):
        # x: (B, L, dm), m: (B, L, 1) float mask
        xt = (x * m).transpose(1, 2)
        cat = torch.cat([self.c3(xt), self.c5(xt), self.c7(xt)], dim=1).transpose(1, 2)
        return self.ln(x + self.drop(self.proj(F.relu(cat)))) * m


class VarConvNeXtBlock(nn.Module):
    """Masked 1D ConvNeXt block (depthwise Conv1d + LayerNorm + inverted bottleneck GELU)."""

    def __init__(self, dm, kernel=5, ffn_mult=2, drop=0.1):
        super().__init__()
        self.dw = nn.Conv1d(dm, dm, kernel, padding=kernel // 2, groups=dm)
        self.ln = nn.LayerNorm(dm)
        self.pw1 = nn.Linear(dm, ffn_mult * dm)
        self.pw2 = nn.Linear(ffn_mult * dm, dm)
        self.drop = nn.Dropout(drop)

    def forward(self, x, m):
        h = self.dw((x * m).transpose(1, 2)).transpose(1, 2)
        h = self.pw2(self.drop(F.gelu(self.pw1(self.ln(h)))))
        return (x + h) * m


class VarGraphNet(nn.Module):
    def __init__(self, kind, mode, flank=0, edge=1, eflank=0, dm=64, layers=3, heads=4, hid=128, head_drop=0.2, gat_drop=0.1, ffn_mult=2,
                 ctx=False, ctx_dim=128):
        super().__init__()
        if kind not in VAR_KINDS:
            raise ValueError(f"kiến trúc độ dài biến thiên lạ: {kind}")
        if mode != "none":
            raise ValueError(f"{kind} chỉ có bản allele-free: dùng !free (nhận '{mode}')")
        self.kind, self.base, self.mode, self.H = kind, kind, mode, 0
        self.flank, self.edge_on, self.eflank = int(flank), int(edge), int(eflank)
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
        if self.eflank:                                       # đưa flank 5 aa vào CẠNH đồ thị (không thêm nút flank)
            self.ef_proj_n = nn.Sequential(nn.LayerNorm(dm), nn.Linear(dm, dm))
            self.ef_proj_c = nn.Sequential(nn.LayerNorm(dm), nn.Linear(dm, dm))
            self.ef_gn = nn.Embedding(16 * N_OFF, dm)         # cổng chọn cạnh nào nhận flank N
            self.ef_gc = nn.Embedding(16 * N_OFF, dm)         # cổng chọn cạnh nào nhận flank C
            nn.init.constant_(self.ef_gn.weight, -2.0)        # khởi tạo cổng nhỏ (~0,12) để đầu huấn luyện không át đặc trưng lõi
            nn.init.constant_(self.ef_gc.weight, -2.0)
            if kind in ("vgat", "vgat1", "vtrans"):
                self.ef_bias = nn.Linear(dm, heads, bias=False)
                nn.init.normal_(self.ef_bias.weight, std=0.02)
            elif kind in SEQ_KINDS:
                self.ef_seq_gate = nn.Linear(2 * dm, dm)
        if kind == "gine":
            self.layers = nn.ModuleList([GINELayer(dm, ffn_mult, gat_drop) for _ in range(layers)])
        elif kind == "egat":
            if dm % heads:
                raise ValueError(f"dmodel {dm} không chia hết cho heads {heads}")
            self.layers = nn.ModuleList([EGATLayer(dm, heads, gat_drop, ffn_mult=ffn_mult) for _ in range(layers)])
        elif kind == "gtrans":
            if dm % heads:
                raise ValueError(f"dmodel {dm} không chia hết cho heads {heads}")
            self.layers = nn.ModuleList([GraphTransformerLayer(dm, heads, gat_drop, ffn_mult=ffn_mult) for _ in range(layers)])
        elif kind == "vtrans":
            if dm % heads:
                raise ValueError(f"dmodel {dm} không chia hết cho heads {heads}")
            self.layers = nn.ModuleList([TransformerEncLayer(dm, heads, gat_drop, ffn_mult=ffn_mult) for _ in range(layers)])
        elif kind == "vgat1":
            if dm % heads:
                raise ValueError(f"dmodel {dm} không chia hết cho heads {heads}")
            self.layers = nn.ModuleList([GATLayer(dm, heads, gat_drop, v2=False, ffn_mult=ffn_mult) for _ in range(layers)])
        elif kind == "vgat":
            if dm % heads:
                raise ValueError(f"dmodel {dm} không chia hết cho heads {heads}")
            self.layers = nn.ModuleList([GATLayer(dm, heads, gat_drop, v2=True, ffn_mult=ffn_mult) for _ in range(layers)])
        elif kind == "vcnn":
            self.layers = nn.ModuleList([VarCNNBlock(dm, drop=gat_drop) for _ in range(layers)])
        elif kind == "vconvnext":
            self.layers = nn.ModuleList([VarConvNeXtBlock(dm, kernel=5, ffn_mult=ffn_mult, drop=gat_drop) for _ in range(layers)])
        elif kind == "vbilstm":
            self.lstm = nn.LSTM(dm, dm // 2, num_layers=max(1, min(layers, 2)), batch_first=True,
                                bidirectional=True, dropout=(gat_drop if layers > 1 else 0.0))
            self.lstm_ln = nn.LayerNorm(dm)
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
        flank_valid = codes[:, LMAX:] != PAD                                  # (B, 10) residue flank thật (không đệm)
        valid = torch.cat([ar[None] < ln[:, None],
                           flank_valid & bool(self.flank),
                           torch.ones(B, 1, dtype=torch.bool, device=dev)], 1)             # (B, 22)
        if self.use_ctx:
            S = aid                                                           # (B,) chỉ số residue đầu peptide trong mảng ctx
            s5 = torch.arange(NFL, device=dev)
            idx = torch.cat([S[:, None] + ar[None], S[:, None] - NFL + s5[None], S[:, None] + ln[:, None] + s5[None]], 1)   # core, flank N, flank C
            ctx_mask = torch.cat([ar[None] < ln[:, None], flank_valid & bool(self.flank or self.eflank)], 1)
            idx = torch.where(ctx_mask, idx, torch.zeros_like(idx)).clamp(0, self.ctx_table.shape[0] - 1)
            p = self.cp(self.ctx_table[idx].float())                          # (B, 21, dm)
            h = h + torch.sigmoid(self.cg(torch.cat([h, p], -1))) * p
        h_flank = h[:, LMAX:]                                                 # giữ riêng biểu diễn flank trước khi mặt nạ nút
        h = torch.cat([h, g], 1)                                              # (B, 22, dm)
        adj = valid[:, :, None] & valid[:, None, :] & self.struct[None]
        h = h * valid.unsqueeze(-1)

        need_eidx = (self.kind in ("gine", "egat", "gtrans")) or (bool(self.eflank) and self.kind not in SEQ_KINDS)
        if need_eidx:
            if self.edge_on or self.eflank:
                s = torch.arange(NFL, device=dev)
                coord = torch.cat([ar[None].expand(B, -1), (s - NFL)[None].expand(B, -1),
                                   ln[:, None] + s[None], torch.zeros(B, 1, dtype=torch.long, device=dev)], 1)
                r = (coord[:, :, None] - coord[:, None, :]).clamp(-16, 16) + 16
                eidx = self.tpair[None] + r
            else:
                eidx = torch.zeros(B, N_NODES, N_NODES, dtype=torch.long, device=dev)
        ef_edge, fn, fc = None, None, None
        if self.eflank:
            mn = flank_valid[:, :NFL].unsqueeze(-1).to(h.dtype)               # (B, 5, 1)
            mc = flank_valid[:, NFL:].unsqueeze(-1).to(h.dtype)               # (B, 5, 1)
            fn = self.ef_proj_n((h_flank[:, :NFL] * mn).sum(1) / mn.sum(1).clamp(min=1))    # (B, dm)
            fc = self.ef_proj_c((h_flank[:, NFL:] * mc).sum(1) / mc.sum(1).clamp(min=1))    # (B, dm)
            if self.kind not in SEQ_KINDS:
                ef_edge = torch.sigmoid(self.ef_gn(eidx)) * fn[:, None, None, :] + torch.sigmoid(self.ef_gc(eidx)) * fc[:, None, None, :]

        if self.kind in SEQ_KINDS:
            core = h[:, :LMAX]
            m_core = (ar[None] < ln[:, None]).unsqueeze(-1).to(core.dtype)
            if self.eflank:
                f_ctx = torch.sigmoid(self.ef_seq_gate(torch.cat([fn, fc], -1))).unsqueeze(1)
                core = (core + f_ctx) * m_core
            if self.kind == "vbilstm":
                packed = nn.utils.rnn.pack_padded_sequence(core, ln.cpu(), batch_first=True, enforce_sorted=False)
                out_p, _ = self.lstm(packed)
                out_c, _ = nn.utils.rnn.pad_packed_sequence(out_p, batch_first=True, total_length=LMAX)
                core = self.lstm_ln(core + out_c) * m_core
            else:
                for layer in self.layers:
                    core = layer(core, m_core)
            mean = core.sum(1) / ln[:, None].to(core.dtype)
            last = core[torch.arange(B, device=dev), ln - 1]
            g_out = (h[:, -1] + fn + fc) if self.eflank else h[:, -1]
            return self.head(torch.cat([g_out, mean, core[:, 1], last], -1)).squeeze(1)

        if self.kind == "gine":
            for layer in self.layers:
                h = layer(h, adj, eidx, ef=ef_edge) * valid.unsqueeze(-1)
        elif self.kind in ("egat", "gtrans"):
            mask = adj | self.eye[None]
            for layer in self.layers:
                h = layer(h, mask, eidx, ef=ef_edge) * valid.unsqueeze(-1)
        else:
            mask = adj | self.eye[None]                                       # GAT / GATv2 / Transformer cần tự nối để hàng không rỗng
            eb = self.ef_bias(ef_edge).permute(0, 3, 1, 2) if ef_edge is not None else None   # (B, h, N, N)
            for layer in self.layers:
                h = layer(h, mask, edge_bias=eb) * valid.unsqueeze(-1)

        mean = (h[:, :LMAX]).sum(1) / ln[:, None].to(h.dtype)                 # nút core không hợp lệ đã bằng 0
        last = h[torch.arange(B, device=dev), ln - 1]
        return self.head(torch.cat([h[:, -1], mean, h[:, 1], last], -1)).squeeze(1)
