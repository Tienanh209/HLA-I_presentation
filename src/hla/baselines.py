# -*- coding: utf-8 -*-
"""K: so với công cụ đã công bố (MHCflurry 2.0, TransHLA, NetMHCpan, MixMHCpred...) trên CHÍNH các hàng của tập test.

Luồng:
  1. export_tests: ghi mỗi tập test ra `results/<run>/baselines/test__<split>__<neg>.csv` (cột `row` = thứ tự hàng của
     Data.test_set, kèm `n_flank`, `c_flank`, nên điểm công cụ ngoài ghép lại đúng hàng).
  2. Chấm điểm bằng công cụ ngoài -> `scores__<tool>__<split>__<neg>.csv` với hai cột `row`, `score`
     (điểm càng cao càng có khả năng trình diện; với %Rank thì đổi dấu trước khi ghi):
     - Allele-free (`hla_af_v3`):
       * `mhcflurry_scores_af`: một lượt chạy sinh cả `mhcflurry_ap` (processing_score, allele-free, dùng flank)
         và `mhcflurry_a12` (max presentation_score trên 12 supertype alleles, dùng flank).
       * `transhla_scores`: `SkywalkerLu/TransHLA_I` (HuggingFace, allele-free, chỉ peptide).
     - Allele-aware (v1/v2): `mhcflurry_scores` (chấm theo từng allele của cột `allele`).
  3. evaluate_external / import_scores: tính AUPRC, AUROC, rec@P0.9 với cùng bootstrap theo nhóm peptide như mô hình
     của ta, ghi vào `metrics.csv` với tên mô hình `ext:<tool>`.

Lưu ý về công bằng (phải nêu trong bài): công cụ ngoài có thể đã huấn luyện trên peptide hoặc protein nằm trong tập test của ta,
và không có ngưỡng chọn trên validation của ta nên chỉ có các chỉ số theo thứ hạng (AUPRC, AUROC, rec@P0.9).
Dòng nào công cụ không cho điểm (allele không hỗ trợ) bị bỏ KHI TÍNH cho công cụ đó; số hàng dùng ghi ở cột n_pos, n_neg.
"""
from __future__ import annotations

import glob
import os
import re
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .metrics import evaluate
from .results import ResultStore

SEP = "__"

# 12 allele đại diện siêu nhóm HLA-A/B (mục 6.8 docs/journal_plan.md)
A12_SUPERTYPES = (
    "HLA-A*01:01", "HLA-A*02:01", "HLA-A*03:01", "HLA-A*24:02", "HLA-A*26:01",
    "HLA-B*07:02", "HLA-B*08:01", "HLA-B*27:05", "HLA-B*39:01", "HLA-B*40:01",
    "HLA-B*58:01", "HLA-B*15:01",
)


def baseline_dir(cfg) -> str:
    return f"{cfg.out_dir}/baselines"


def k_negs(cfg) -> list[str]:
    return list(cfg.k_negs) if cfg.k_negs else [cfg.train_neg]


def netmhcpan_allele(a: str) -> str:
    """HLA-A*02:01 -> HLA-A02:01 (định dạng của NetMHCpan)."""
    return a.replace("*", "")


def test_path(cfg, split, neg) -> str:
    return f"{baseline_dir(cfg)}/test{SEP}{split}{SEP}{neg}.csv"


def score_path(cfg, tool, split, neg) -> str:
    return f"{baseline_dir(cfg)}/scores{SEP}{tool}{SEP}{split}{SEP}{neg}.csv"


def export_tests(cfg, data, log=print, splits=None, negs=None):
    """Ghi các tập test ra CSV cho công cụ ngoài (gồm peptide, allele, n_flank, c_flank, label)."""
    os.makedirs(baseline_dir(cfg), exist_ok=True)
    out = []
    for split in splits or cfg.k_splits:
        for neg in negs or k_negs(cfg):
            df = data.test_df(split, neg)
            if len(df) == 0:
                log(f"   bỏ {split}|{neg}: không có hàng")
                continue
            nf = df["n_flank"].fillna("").astype(str).values if "n_flank" in df.columns else [""] * len(df)
            cf = df["c_flank"].fillna("").astype(str).values if "c_flank" in df.columns else [""] * len(df)
            fn = test_path(cfg, split, neg)
            pd.DataFrame(dict(
                row=np.arange(len(df)),
                peptide=df.peptide.values,
                allele=df.allele.values,
                allele_netmhcpan=[netmhcpan_allele(a) for a in df.allele.values],
                n_flank=nf,
                c_flank=cf,
                label=df.label.values.astype(np.int8),
            )).to_csv(fn, index=False)
            log(f"   {fn}: {len(df):,} hàng, {int(df.label.sum()):,} dương, {df.allele.nunique()} allele")
            out.append(fn)
    return out


def _exported_items(cfg, splits=None, negs=None):
    """Danh sách (split, neg, path) của các file test đã export."""
    items = []
    for split in splits or cfg.k_splits:
        for neg in negs or k_negs(cfg):
            p = test_path(cfg, split, neg)
            if os.path.exists(p):
                items.append((split, neg, p))
    return items


def _netmhcpan_el_scores(output, peptides, alleles):
    """Read one Score_EL per input peptide and requested allele."""
    scores = {}
    columns = None
    for line in output.splitlines():
        fields = line.split()
        if fields[:3] == ["Pos", "MHC", "Peptide"] and "Score_EL" in fields:
            columns = fields.index("Score_EL")
        elif columns is not None and len(fields) > columns and fields[0].isdigit():
            allele, peptide = netmhcpan_allele(fields[1]), fields[2]
            key = (peptide, allele)
            score = float(fields[columns])
            if key in scores or peptide not in peptides or allele not in alleles or not np.isfinite(score):
                raise ValueError(f"Invalid or duplicate NetMHCpan score for {peptide}, {allele}")
            scores[key] = score
    if len(scores) != len(peptides) * len(alleles):
        raise ValueError(f"NetMHCpan returned {len(scores)} scores for {len(peptides)} peptides and {len(alleles)} alleles")
    return [max(scores[peptide, allele] for allele in alleles) for peptide in peptides]


def netmhcpan_scores_af(cfg, executable, runtime_dir=None, chunk_size=2048, overwrite=False, log=print):
    """Score the union of exported peptides, then emit scores in original row order."""
    items = _exported_items(cfg)
    if len(items) != len(cfg.k_splits) * len(k_negs(cfg)):
        raise ValueError("Export all configured benchmark splits before running NetMHCpan")
    outputs = [(path, score_path(cfg, "netmhcpan_a12", split, neg)) for split, neg, path in items]
    pending = {dst for _, dst in outputs if overwrite or not os.path.exists(dst)}
    if not pending:
        return
    frames = [(pd.read_csv(path, usecols=["row", "peptide"], keep_default_na=False), dst)
              for path, dst in outputs]
    peptides = sorted(set().union(*(frame.peptide for frame, _ in frames)))
    if any(not re.fullmatch(r"[A-Z]{8,11}", peptide) for peptide in peptides):
        raise ValueError("Expected uppercase 8–11-mer peptide inputs for NetMHCpan")
    alleles = tuple(netmhcpan_allele(a) for a in A12_SUPERTYPES)
    command = [str(executable), "-p", "-a", ",".join(alleles)]
    env = os.environ.copy()
    if runtime_dir:
        runtime_dir = str(Path(runtime_dir).resolve())
        command.extend(["-rdir", runtime_dir])
        env["NETMHCpan"] = runtime_dir
    cache = Path(baseline_dir(cfg)) / "netmhcpan_a12_chunks"
    cache.mkdir(exist_ok=True)
    by_peptide = {}
    with tempfile.TemporaryDirectory(prefix="netmhcpan-") as tmp:
        env["TMPDIR"] = tmp
        input_path = Path(tmp) / "inputs.pep"
        for start in range(0, len(peptides), chunk_size):
            batch = peptides[start:start + chunk_size]
            saved = cache / f"{start:09d}.csv"
            if saved.exists() and not overwrite:
                cached = pd.read_csv(saved, keep_default_na=False)
                if cached.peptide.tolist() != batch or not np.isfinite(cached.score).all():
                    raise ValueError(f"NetMHCpan cache does not match this input: {saved}")
                values = cached.score.tolist()
            else:
                input_path.write_text("\n".join(batch) + "\n")
                result = subprocess.run([*command, str(input_path)], capture_output=True, text=True, env=env)
                if result.returncode:
                    detail = (result.stderr or result.stdout).strip().splitlines()[-8:]
                    raise RuntimeError(f"NetMHCpan exited {result.returncode}: {' | '.join(detail)}")
                values = _netmhcpan_el_scores(result.stdout, dict.fromkeys(batch), alleles)
                partial = saved.with_suffix(".tmp")
                pd.DataFrame(dict(peptide=batch, score=values)).to_csv(partial, index=False)
                partial.replace(saved)
            by_peptide.update(zip(batch, values))
            log(f"   NetMHCpan {min(start + chunk_size, len(peptides)):,}/{len(peptides):,} peptides")
    for frame, dst in frames:
        if dst not in pending:
            continue
        partial = Path(dst).with_suffix(".tmp")
        frame.assign(score=frame.peptide.map(by_peptide))[["row", "score"]].to_csv(partial, index=False)
        partial.replace(dst)


def mhcflurry_scores(test_csv: str, out_csv: str, log=print):
    """Điểm presentation_score của MHCflurry 2.0 cho tập allele-aware (có cột allele thật)."""
    from mhcflurry import Class1PresentationPredictor    # nạp muộn: chỉ cài trên Colab
    pred = Class1PresentationPredictor.load()
    df = pd.read_csv(test_csv, keep_default_na=False)
    has_flank = "n_flank" in df.columns and "c_flank" in df.columns
    score = np.full(len(df), np.nan)
    for allele, g in df.groupby("allele", sort=False):
        try:
            kw = dict(peptides=g.peptide.tolist(), alleles=[allele], verbose=0, throw=False)
            if has_flank:
                kw["n_flanks"] = g.n_flank.tolist()
                kw["c_flanks"] = g.c_flank.tolist()
            r = pred.predict(**kw)
        except Exception as e:                                # noqa: BLE001
            log(f"   {allele}: bỏ ({type(e).__name__}: {str(e)[:100]})")
            continue
        if "peptide_num" in r:
            r = r.sort_values("peptide_num")
        score[g.index.values] = r["presentation_score"].to_numpy()
    n_nan = int(np.isnan(score).sum())
    log(f"   mhcflurry: {len(df) - n_nan:,}/{len(df):,} hàng có điểm")
    pd.DataFrame(dict(row=df.row, score=score)).to_csv(out_csv, index=False)


def mhcflurry_scores_af(cfg, alleles=A12_SUPERTYPES, tag="a12", chunk_size=50_000, overwrite=False, log=print):
    """Chấm MHCflurry 2.0 cho tập allele-free (một lượt ra cả `mhcflurry_ap` và `mhcflurry_<tag>`).

    Khử trùng (peptide, n_flank, c_flank) trên toàn bộ các file test đã export để mỗi ngữ cảnh chỉ chấm một lần.
    `mhcflurry_ap` = processing_score (allele-free, dùng flank);
    `mhcflurry_<tag>` = presentation_score lớn nhất trên tập `alleles` (mặc định A12, dùng flank).
    """
    items = _exported_items(cfg)
    if not items:
        raise FileNotFoundError(f"Chưa thấy file test__*.csv trong {baseline_dir(cfg)}: chạy `export` trước.")
    pending = []
    for split, neg, p in items:
        p_ap = score_path(cfg, "mhcflurry_ap", split, neg)
        p_al = score_path(cfg, f"mhcflurry_{tag}", split, neg)
        if overwrite or not (os.path.exists(p_ap) and os.path.exists(p_al)):
            pending.append((split, neg, p, p_ap, p_al))
    if not pending:
        log(f"   mhcflurry_ap và mhcflurry_{tag} đã đủ file điểm, bỏ qua (--overwrite để chạy lại)")
        return

    from mhcflurry import Class1PresentationPredictor    # nạp muộn: chỉ cài trên Colab
    t0 = time.time()
    dfs = []
    keys_set = set()
    for split, neg, p, p_ap, p_al in pending:
        df = pd.read_csv(p, usecols=["row", "peptide", "n_flank", "c_flank"], keep_default_na=False)
        dfs.append((split, neg, df, p_ap, p_al))
        keys_set.update(zip(df.peptide.values, df.n_flank.values, df.c_flank.values))
    uniq = sorted(keys_set)
    n_u = len(uniq)
    log(f"   mhcflurry (AF, {len(alleles)} allele): {n_u:,} cặp (peptide, flank) duy nhất từ {len(pending)} tập test")

    pred = Class1PresentationPredictor.load()
    ap_arr = np.empty(n_u, dtype=np.float32)
    pr_arr = np.empty(n_u, dtype=np.float32)
    al_list = list(alleles)
    al_arg = al_list if len(al_list) <= 6 else {f"g{j}": al_list[j:j + 6] for j in range(0, len(al_list), 6)}
    for i in range(0, n_u, chunk_size):
        chunk = uniq[i:i + chunk_size]
        peps = [c[0] for c in chunk]
        nfs = [c[1] for c in chunk]
        cfs = [c[2] for c in chunk]
        r = pred.predict(peptides=peps, n_flanks=nfs, c_flanks=cfs, alleles=al_arg, verbose=0)
        if isinstance(al_arg, dict):
            g = r.groupby("peptide_num", sort=True)
            ap_vals = g["processing_score"].first().to_numpy(dtype=np.float32)
            pr_vals = g["presentation_score"].max().to_numpy(dtype=np.float32)
        else:
            if "peptide_num" in r:
                r = r.sort_values("peptide_num")
            ap_vals = r["processing_score"].to_numpy(dtype=np.float32)
            pr_vals = r["presentation_score"].to_numpy(dtype=np.float32)
        assert len(ap_vals) == len(chunk), f"MHCflurry trả {len(ap_vals)} hàng, kỳ vọng {len(chunk)}"
        ap_arr[i:i + len(chunk)] = ap_vals
        pr_arr[i:i + len(chunk)] = pr_vals
        done = min(i + chunk_size, n_u)
        log(f"      [{done:,}/{n_u:,}] ({time.time() - t0:.0f}s)")

    idx_map = {k: i for i, k in enumerate(uniq)}
    for split, neg, df, p_ap, p_al in dfs:
        idx = np.fromiter((idx_map[k] for k in zip(df.peptide.values, df.n_flank.values, df.c_flank.values)),
                          dtype=np.int64, count=len(df))
        pd.DataFrame(dict(row=df.row.values, score=ap_arr[idx])).to_csv(p_ap, index=False)
        pd.DataFrame(dict(row=df.row.values, score=pr_arr[idx])).to_csv(p_al, index=False)
        log(f"   đã ghi {os.path.basename(p_ap)} & {os.path.basename(p_al)} ({len(df):,} hàng)")


def _extract_transhla_probs(out):
    """Rút xác suất lớp dương (1D float32) từ đầu ra của SkywalkerLu/TransHLA_I."""
    import torch
    logits = out[0] if isinstance(out, (tuple, list)) else out
    if hasattr(logits, "logits"):
        logits = logits.logits
    logits = logits.detach().float()
    if logits.ndim == 2 and logits.shape[1] == 2:
        row_sum = logits.sum(dim=-1)
        is_prob = bool((logits.min() >= -1e-4) and (logits.max() <= 1.0 + 1e-4) and ((row_sum - 1.0).abs().max() < 1e-2))
        probs = logits[:, 1] if is_prob else torch.softmax(logits, dim=-1)[:, 1]
    else:
        probs = logits.reshape(-1)
    return probs.cpu().numpy().astype(np.float32)


def transhla_scores(cfg, model_id="SkywalkerLu/TransHLA_I", tokenizer_id="facebook/esm2_t33_650M_UR50D",
                    batch_size=512, max_len=16, overwrite=False, log=print):
    """Chấm điểm TransHLA_I (allele-free, chỉ peptide 8-14 aa) cho mọi file test đã export.

    Cần: `pip install transformers fair-esm` và GPU (T4/L4). Khử trùng peptide trên toàn bộ tập test trước khi chạy.
    """
    items = _exported_items(cfg)
    if not items:
        raise FileNotFoundError(f"Chưa thấy file test__*.csv trong {baseline_dir(cfg)}: chạy `export` trước.")
    pending = []
    for split, neg, p in items:
        p_out = score_path(cfg, "transhla", split, neg)
        if overwrite or not os.path.exists(p_out):
            pending.append((split, neg, p, p_out))
    if not pending:
        log("   transhla đã đủ file điểm, bỏ qua (--overwrite để chạy lại)")
        return

    import torch
    from transformers import AutoModel, AutoTokenizer

    t0 = time.time()
    dfs = []
    peps_set = set()
    for split, neg, p, p_out in pending:
        df = pd.read_csv(p, usecols=["row", "peptide"], keep_default_na=False)
        dfs.append((split, neg, df, p_out))
        peps_set.update(df.peptide.values)
    uniq = sorted(peps_set)
    n_u = len(uniq)
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    log(f"   transhla ({model_id}, {dev}): {n_u:,} peptide duy nhất từ {len(pending)} tập test")

    cache = cfg.hf_cache if os.path.isdir(os.path.dirname(cfg.hf_cache) or ".") else None
    tokenizer = AutoTokenizer.from_pretrained(tokenizer_id, cache_dir=cache)
    model = AutoModel.from_pretrained(model_id, trust_remote_code=True, low_cpu_mem_usage=False, cache_dir=cache).to(dev)
    model.eval()
    pad_id = tokenizer.pad_token_id if tokenizer.pad_token_id is not None else 1

    scores = np.empty(n_u, dtype=np.float32)
    use_bf16 = dev.type == "cuda" and torch.cuda.is_bf16_supported()
    with torch.no_grad():
        for i in range(0, n_u, batch_size):
            batch = uniq[i:i + batch_size]
            ids = tokenizer(batch, add_special_tokens=True)["input_ids"]
            padded = [seq[:max_len] + [pad_id] * max(0, max_len - len(seq)) for seq in ids]
            x = torch.tensor(padded, dtype=torch.long, device=dev)
            if use_bf16:
                with torch.amp.autocast("cuda", dtype=torch.bfloat16):
                    probs = _extract_transhla_probs(model(x))
            else:
                probs = _extract_transhla_probs(model(x))
            scores[i:i + len(batch)] = probs
            if i == 0:
                log(f"      batch đầu (bf16={use_bf16}): min={probs.min():.4f}, mean={probs.mean():.4f}, max={probs.max():.4f}")
            done = min(i + batch_size, n_u)
            if done == n_u or (done // batch_size) % 200 == 0:
                log(f"      [{done:,}/{n_u:,}] ({time.time() - t0:.0f}s)")

    idx_map = {p: i for i, p in enumerate(uniq)}
    for split, neg, df, p_out in dfs:
        idx = np.fromiter((idx_map[p] for p in df.peptide.values), dtype=np.int64, count=len(df))
        pd.DataFrame(dict(row=df.row.values, score=scores[idx])).to_csv(p_out, index=False)
        log(f"   đã ghi {os.path.basename(p_out)} ({len(df):,} hàng)")


def find_score_files(cfg):
    """[(tool, split, neg, path)] của mọi file điểm trong thư mục baselines."""
    out = []
    for p in sorted(glob.glob(f"{baseline_dir(cfg)}/scores{SEP}*{SEP}*{SEP}*.csv")):
        m = re.fullmatch(rf"scores{SEP}(.+?){SEP}(.+?){SEP}(.+)\.csv", os.path.basename(p))
        if m:
            out.append((m.group(1), m.group(2), m.group(3), p))
    return out


def _score_external_files(cfg, data, store: ResultStore, log=print):
    """Chấm chỉ số cho mọi file `scores__<tool>__<split>__<neg>.csv` vào ResultStore (cùng bootstrap với mô hình ta)."""
    files = find_score_files(cfg)
    if not files:
        log(f"   chưa có file điểm công cụ ngoài ở {baseline_dir(cfg)} (scores__<tool>__<split>__<neg>.csv): "
            f"xem scripts/baselines.py.")
        return []
    allowed_negs = set(k_negs(cfg))
    rows_out = []
    for tool, split, neg, path in files:
        if split not in cfg.k_splits or neg not in allowed_negs:
            continue
        d = data.test_set(split, neg)
        sc = pd.read_csv(path)
        if len(sc) != d.n or not np.array_equal(sc.row.values, np.arange(d.n)):
            raise ValueError(f"{path}: {len(sc)} hàng, cột row phải là 0..{d.n - 1} theo đúng thứ tự file test "
                             f"(đã export lại sau khi dataset đổi chưa?)")
        s_all = sc.score.to_numpy(float)
        name = f"ext:{tool}"
        todo = [(f"{split}|{neg}", None)]
        if set(d.al) != {"ANY"}:
            for a in sorted(set(d.al[d.y == 1])):
                if (d.y[d.al == a] == 1).sum() >= cfg.min_per_allele_test:
                    todo.append((f"{split}:{a}|{neg}", a))
        rng = np.random.default_rng(0)
        for label, a in todo:
            if not store.has("K", name, label, 0):
                mask = np.isfinite(s_all) & (np.ones(d.n, bool) if a is None else (d.al == a))
                dd = d.sub(mask)
                if len(set(dd.y)) < 2 or dd.y.sum() < 10:
                    continue
                store.add(dict(exp="K", model=name, test_set=label, test_neg=neg, train_neg="", n_train=0, plm="", seed=0,
                               **evaluate(dd.y, s_all[mask], pd.factorize(dd.pep)[0], rng, cfg.n_boot)))
        r = store.find("K", name, f"{split}|{neg}", 0)
        if r:
            rows_out.append(r)
            log(f"   K {name:<18} {split:<15} neg={neg}  AUPRC={r['auprc']:.3f} "
                f"[{r['auprc_lo']:.3f}-{r['auprc_hi']:.3f}] (chance {r['chance_auprc']:.3f}, {r['n_pos']} dương)  "
                f"rec@P0.9={r['rec90']:.3f}  AUROC={r['auroc']:.3f}")
    return rows_out


def import_scores(S):
    """Ghi điểm các công cụ ngoài vào metrics.csv (exp K trong train.py --run K)."""
    return _score_external_files(S.cfg, S.data, S.store, S.log)


def evaluate_external(cfg, data, log=print):
    """Đánh giá độc lập các file điểm công cụ ngoài (không cần huấn luyện mô hình ta), lưu metrics.csv & summary_baselines.csv."""
    os.makedirs(cfg.out_dir, exist_ok=True)
    store = ResultStore(f"{cfg.out_dir}/metrics.csv")
    rows = _score_external_files(cfg, data, store, log)
    if rows:
        cols = ["model", "test_set", "test_neg", "n_pos", "n_neg", "chance_auprc",
                "auprc", "auprc_lo", "auprc_hi", "auroc", "auroc_lo", "auroc_hi", "rec90"]
        df = pd.DataFrame(rows)[[c for c in cols if c in rows[0]]]
        out_csv = f"{cfg.out_dir}/summary_baselines.csv"
        df.to_csv(out_csv, index=False)
        log(f"\nĐã lưu: {cfg.out_dir}/metrics.csv và {out_csv}")
    return rows
