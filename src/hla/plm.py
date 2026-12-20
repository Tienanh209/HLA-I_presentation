# -*- coding: utf-8 -*-
"""PLM (ESM-2, ESM C, ProtBert, ProtT5): tính embedding từng vị trí, cache ra đĩa."""
from __future__ import annotations

import json
import os
import time

import numpy as np
import torch

from .data import L, encode

PLM_IDS = {"150M": "facebook/esm2_t30_150M_UR50D", "650M": "facebook/esm2_t33_650M_UR50D",
           "esmc300m": "biohub/ESMC-300M", "esmc600m": "biohub/ESMC-600M",
           "protbert": "Rostlab/prot_bert", "prott5": "Rostlab/prot_t5_xl_half_uniref50-enc",
           "ankh": "ElnaggarLab/ankh-base", "amplify350m": "chandar-lab/AMPLIFY_350M"}
PLM_H = {"150M": 640, "650M": 1280, "esmc300m": 960, "esmc600m": 1152,
         "protbert": 1024, "prott5": 1024, "ankh": 768, "amplify350m": 960}


class PLMStore:
    """Embedding (n, 9, H) float16 của peptide, theo tag PLM. Tag bắt đầu bằng 'fake' dùng cho kiểm thử."""

    def __init__(self, cfg, device, peptides, log=print):
        self.cfg, self.dev, self.log = cfg, device, log
        self.pool = peptides                       # pool cố định: embedding của nó được cache ra đĩa
        self._model = {}                           # tag -> (tokenizer, model, cần_cách_khoảng)
        self._idx, self._arr, self._extra = {}, {}, {}

    # ------------------------------------------------------------------ nạp mô hình
    def _load(self, tag):
        if tag in self._model:
            return self._model[tag]
        self.free()
        mid, hc = PLM_IDS.get(tag, tag), self.cfg.hf_cache
        remote = False                            # ESM C: True nếu phải dùng mã nguồn từ hub (xem bên dưới)
        if "prot_t5" in mid or "ankh" in mid:
            from transformers import T5EncoderModel
            mod = T5EncoderModel.from_pretrained(mid, cache_dir=hc)
        elif "prot_bert" in mid:
            # config.json của Rostlab/prot_bert không có "model_type" nên AutoModel không nhận ra
            from transformers import BertModel
            mod = BertModel.from_pretrained(mid, cache_dir=hc)
        elif "AMPLIFY" in mid:
            try:
                import xformers.ops  # noqa: F401
            except ImportError:
                import sys, types, torch.nn as nn, torch.nn.functional as F
                # Pure-PyTorch shim matching xformers.ops.SwiGLU state_dict keys (w12, w3) and SDPA fallback
                class _SwiGLU(nn.Module):
                    def __init__(self, in_features, hidden_features, out_features=None, bias=True):
                        super().__init__()
                        out_features = out_features or in_features
                        self.w12 = nn.Linear(in_features, 2 * hidden_features, bias=bias)
                        self.w3 = nn.Linear(hidden_features, out_features, bias=bias)
                    def forward(self, x):
                        x1, x2 = self.w12(x).chunk(2, dim=-1)
                        return self.w3(F.silu(x1) * x2)
                def _mea(query, key, value, attn_bias=None, p=0.0, scale=None):
                    # xformers expects (B, L, H, D); torch SDPA expects (B, H, L, D)
                    q, k, v = query.transpose(1, 2), key.transpose(1, 2), value.transpose(1, 2)
                    if attn_bias is not None and attn_bias.ndim == 4:
                        attn_bias = attn_bias.to(q.dtype)
                    out = F.scaled_dot_product_attention(q, k, v, attn_mask=attn_bias, dropout_p=p, scale=scale)
                    return out.transpose(1, 2)
                xf = types.ModuleType("xformers")
                xfo = types.ModuleType("xformers.ops")
                xfo.SwiGLU = _SwiGLU
                xfo.memory_efficient_attention = _mea
                xf.ops = xfo
                sys.modules.setdefault("xformers", xf)
                sys.modules.setdefault("xformers.ops", xfo)
                import transformers.dynamic_module_utils as _dmu
                _orig_check = _dmu.check_imports
                _dmu.check_imports = lambda fn, _orig=_orig_check: [p for p in _orig(fn) if p != "xformers"]
            from transformers import AutoModel
            remote = True
            mod = AutoModel.from_pretrained(mid, cache_dir=hc, trust_remote_code=True, low_cpu_mem_usage=False)
            if hasattr(mod, "freqs_cis") and getattr(mod.freqs_cis, "is_meta", False):
                # transformers v5 initializes non-buffer attrs on meta device; recompute rotary freqs cleanly
                rot_mod = sys.modules[mod.__class__.__module__]
                mod.freqs_cis = rot_mod.precompute_freqs_cis(
                    mod.config.hidden_size // mod.config.num_attention_heads,
                    mod.config.max_length,
                ).to(self.dev)
        elif "ESMC" in mid:
            # ESM C (EvolutionaryScale / Biohub). transformers >= 5 có sẵn bản port (EsmcModel): nạp thẳng, không cần
            # gói `esm`. Đã kiểm trên Colab (transformers 5.24): biohub/ESMC-300M -> (n, 11, 960), 11 = <cls> + 9 + <eos>.
            # Dự phòng: trust_remote_code chạy gói `esm` (pip install esm zstd ...), dễ vỡ vì thiếu phụ thuộc.
            from transformers import AutoModel
            try:
                mod = AutoModel.from_pretrained(mid, cache_dir=hc)
            except Exception as e:                # noqa: BLE001
                self.log(f"   ESM C: bản port của transformers lỗi ({type(e).__name__}); thử trust_remote_code")
                remote = True
                mod = AutoModel.from_pretrained(mid, cache_dir=hc, trust_remote_code=True)
        else:
            from transformers import AutoModel
            mod = AutoModel.from_pretrained(mid, cache_dir=hc)
        try:
            from transformers import AutoTokenizer
            tok = AutoTokenizer.from_pretrained(mid, do_lower_case=False, cache_dir=hc,
                                                **({"trust_remote_code": True} if remote else {}))
        except Exception as e:
            from huggingface_hub import hf_hub_download
            if "prot_t5" in mid:
                # ProtT5: transformers đọc spiece.model qua protobuf và vỡ khi protobuf của Colab không khớp. Dùng thẳng
                # thư viện sentencepiece (không cần protobuf): mỗi acid amin một mảnh "▁X", rồi </s>
                self.log(f"   tokenizer của transformers lỗi ({type(e).__name__}); dùng sentencepiece trực tiếp")
                import sentencepiece as spm
                tok = ("t5", spm.SentencePieceProcessor(model_file=hf_hub_download(mid, "spiece.model", cache_dir=hc)))
            else:
                # ProtBert không dựng được tokenizer bằng transformers: tự đọc vocab.txt và ghép [CLS] + 9 residue + [SEP]
                self.log(f"   tokenizer của transformers lỗi ({type(e).__name__}); tự dựng từ vocab.txt")
                with open(hf_hub_download(mid, "vocab.txt", cache_dir=hc)) as fh:
                    tok = ("manual", {w.strip(): i for i, w in enumerate(fh)})
        self._model[tag] = (tok, mod.to(self.dev).eval(), "prot_" in mid)
        return self._model[tag]

    def free(self):
        """Trả VRAM của PLM đang nạp. Embedding vẫn nằm trên đĩa."""
        self._model.clear()
        self._extra.clear()
        if self.dev.type == "cuda":
            torch.cuda.empty_cache()

    # ------------------------------------------------------------------ tính
    def _compute(self, tag, peps):
        if tag.startswith("fake"):
            R = np.random.default_rng(0).normal(size=(20, 32)).astype(np.float16)
            return np.stack([R[np.clip(encode([p], L)[0], 0, 19)] for p in peps])
        mid = PLM_IDS.get(tag, tag)
        tok, mod, spaced = self._load(tag)
        bs = 256 if ("650M" in mid or "prot" in mid) else 512 if "ESMC-600M" in mid else 1024
        out = []
        for i in range(0, len(peps), bs):
            b = peps[i:i + bs]
            if isinstance(tok, tuple):
                if tok[0] == "t5":                # sentencepiece: 9 mảnh + </s>
                    sp = tok[1]
                    rows = [sp.encode(" ".join(p)) + [sp.eos_id()] for p in b]
                    assert all(len(r) == L + 1 for r in rows), f"ProtT5: số mảnh khác {L + 1}: {rows[0]}"
                    ids = torch.tensor(rows)
                else:
                    v = tok[1]
                    cls, sep, unk = v.get("[CLS]", 2), v.get("[SEP]", 3), v.get("[UNK]", 1)
                    ids = torch.tensor([[cls] + [v.get(a, unk) for a in p] + [sep] for p in b])
                tk = {"input_ids": ids.to(self.dev), "attention_mask": torch.ones_like(ids).to(self.dev)}
            else:
                tk = tok([" ".join(p) for p in b] if spaced else b, return_tensors="pt", padding=True).to(self.dev)
            with torch.no_grad():
                h = mod(**tk).last_hidden_state
            # ESM-2, ESM C và ProtBert: [CLS] + 9 residue + [SEP]/[EOS]. Bộ mã hoá ProtT5: 9 residue + [EOS]
            h = h[:, :L] if "prot_t5" in mid else h[:, 1:L + 1]
            out.append(h.float().cpu().numpy().astype(np.float16))
        return np.concatenate(out)

    def _build(self, tag):
        d = f"{self.cfg.emb_dir}/{tag}"
        os.makedirs(d, exist_ok=True)
        fp, fn = f"{d}/emb.npy", f"{d}/peptides.txt"
        peps = self.pool
        if os.path.exists(fp) and os.path.exists(fn):
            have = open(fn).read().split()
            if have == peps:
                self._idx[tag] = {p: i for i, p in enumerate(have)}
                self._arr[tag] = np.load(fp, mmap_mode="r")
                self.log(f"   cache {tag}: dùng lại {len(have):,} peptide ({os.path.getsize(fp) / 1e9:.2f} GB)")
                return
            self.log(f"   cache {tag}: pool đã đổi ({len(have):,} -> {len(peps):,}), tính lại")
        H = self._compute(tag, peps[:2]).shape[-1]
        self.log(f"   cache {tag}: tính {len(peps):,} peptide, H={H}, {len(peps) * L * H * 2 / 1e9:.2f} GB -> {fp}")
        arr = np.lib.format.open_memmap(fp, mode="w+", dtype=np.float16, shape=(len(peps), L, H))
        step, t0 = 20_000, time.time()
        for i in range(0, len(peps), step):
            arr[i:i + step] = self._compute(tag, peps[i:i + step])
            self.log(f"      {min(i + step, len(peps)):,}/{len(peps):,} ({time.time() - t0:.0f}s)")
        arr.flush()
        del arr
        open(fn, "w").write("\n".join(peps))
        json.dump(dict(tag=tag, model=PLM_IDS.get(tag, tag), H=int(H), n=len(peps)), open(f"{d}/meta.json", "w"))
        self._idx[tag] = {p: i for i, p in enumerate(peps)}
        self._arr[tag] = np.load(fp, mmap_mode="r")
        self._model.pop(tag, None)

    def embed(self, peps, tag):
        """(n, 9, H) float16. Từ cache đĩa; peptide ngoài pool thì tính tạm trong RAM."""
        if tag not in self._arr:
            self._build(tag)
        idx, arr = self._idx[tag], self._arr[tag]
        miss = [p for p in dict.fromkeys(peps) if p not in idx]
        if not miss:
            return np.asarray(arr[[idx[p] for p in peps]])
        extra = self._extra.setdefault(tag, {})
        todo = [p for p in miss if p not in extra]
        if todo:
            self.log(f"      {len(todo):,} peptide ngoài pool cache: tính tạm trong RAM")
            for p, v in zip(todo, self._compute(tag, todo)):
                extra[p] = v
        rows = np.array([idx.get(p, -1) for p in peps])
        out = np.zeros((len(peps), L, arr.shape[-1]), np.float16)
        ok = rows >= 0
        if ok.any():
            out[ok] = arr[rows[ok]]
        for i in np.nonzero(~ok)[0]:
            out[i] = extra[peps[i]]
        return out
