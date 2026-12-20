"""Run and summarize one AF811 seed at a time."""
from __future__ import annotations

import json
from dataclasses import asdict
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from .af811_data import DATA_SEED, cohort_id
from .af811_cohorts import source_digest
from .af811_external import ScoreUnavailable, retrained_scores, zero_scores
from .af811_plan import by_fit
from .metrics import evaluate, threshold_f1

MEASURES = ["chance_auprc", "auprc", "auroc", "mcc", "f1", "recall", "rec90"]
KEYS = ["group", "backend", "model", "context", "train_decoy", "test_decoy", "split", "target_ratio", "view"]


def atomic_csv(df, path):
    tmp = path.with_suffix(".tmp")
    df.to_csv(tmp, index=False)
    tmp.replace(path)


def verify_run(directory, cfg, parquet):
    directory.mkdir(parents=True, exist_ok=True)
    descriptor = {"protocol": 1, "pool_sha256": source_digest(parquet), "settings": cfg}
    path = directory / "protocol.json"
    if path.exists() and json.loads(path.read_text()) != descriptor:
        raise ValueError(f"Pool or settings changed. Use a new run directory instead of {directory}")
    path.write_text(json.dumps(descriptor, indent=2) + "\n")


def verify_training(directory, epochs):
    path = directory / "training.json"
    settings = {"epochs": epochs}
    if path.exists() and json.loads(path.read_text()) != settings:
        raise ValueError(f"Epoch budget changed. Use a new run directory instead of {directory}")
    path.write_text(json.dumps(settings, indent=2) + "\n")


def local_model(data, fit, seed, settings, device, cache):
    from sklearn.metrics import average_precision_score

    tr = data.dataset(data.training(fit.train_decoy, seed), settings["contexts"].get(fit.context))
    va = data.dataset(data.evaluation("val", fit.train_decoy), settings["contexts"].get(fit.context))
    context = settings["contexts"][fit.context] if fit.context else None
    if fit.backend == "classical":
        from .classical import ctx_pool_features, make_model, onehot_features, score_dataset

        if context:
            arr = np.load(Path(data.cfg.ds_dir) / context / "ctx_emb.npy", mmap_mode="r")

            def features(d):
                return ctx_pool_features(d, arr, use_flank=fit.spec != "plm_lr")
        else:
            def features(d):
                return onehot_features(d, use_flank=False)

        model = make_model(fit.spec, seed)
        best_epoch, history, score_options = None, (), {}
        if fit.spec == "plm_lightgbm":
            model.fit(features(tr), tr.y, eval_set=[(features(va), va.y)], eval_metric="average_precision")
            history = model.evals_result_["valid_0"]["average_precision"]
            best_epoch = int(np.argmax(history)) + 1
            score_options["num_iteration"] = best_epoch
        else:
            model.fit(features(tr), tr.y)

        def score(d):
            return score_dataset(model, d, features, **score_options)

        val_scores = score(va)
        return score, val_scores, best_epoch, average_precision_score(va.y, val_scores), tr.n, history

    from .models import Session, Spec
    from .settings import Config

    if cache.get("context") != context:
        cache.clear()
    cache["context"] = context

    def context_array():
        return np.load(Path(data.cfg.ds_dir) / context / "ctx_emb.npy", mmap_mode="c")

    cfg = Config(epochs=settings["epochs"], batch=settings["batch"], ctx_dir=context)
    sess = Session(cfg, SimpleNamespace(alleles=data.alleles, ctx_array=context_array), None, None, device)
    sess._ctx = cache.get("tensor")
    sess.seed = seed
    sess._reseed(f"{fit.spec}@{fit.train_decoy}")
    net, tag = sess.train_net(Spec.parse(fit.spec, None, fit.train_decoy), tr, va)
    cache["tensor"] = sess._ctx

    def score(d):
        return sess.predict(net, sess._ins(d, tag))

    return score, score(va), net.best_epoch, net.val_auprc, tr.n, net.val_history


def targets(data, job, split, frame):
    if job.group == "length":
        length = frame.peptide.str.len()
        for n in range(8, 12):
            yield f"length:{n}", length.eq(n).to_numpy()
    else:
        yield "all", np.ones(len(frame), dtype=bool)
    yield from data.appendix_views(frame, split)


def report_row(frame, scores, threshold, n_boot):
    y = frame.label.to_numpy()
    if not frame.empty and np.unique(y).size == 2:
        groups = pd.factorize(frame.protein, sort=True)[0]
        row = evaluate(y, scores, groups, np.random.default_rng(DATA_SEED), n_boot, thr_f1=threshold)
        precision, recall = row["f1_precision"], row["f1_recall"]
        f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
        row.update(mcc=row["f1_mcc"], f1=f1, recall=recall, status="ok")
        return {k: v for k, v in row.items() if not k.endswith("accuracy")}
    return dict(n_pos=int(y.sum()), n_neg=int(len(y) - y.sum()),
                chance_auprc=float(y.mean()) if len(y) else np.nan, status="insufficient_classes")


def run_seed(directory, settings, data, external_cfg, seed, device, groups=None):
    path = directory / f"seed_{seed}.csv"
    existing = pd.read_csv(path, keep_default_na=False) if path.exists() else pd.DataFrame()
    rows = existing.to_dict("records")
    done = set(map(tuple, existing[KEYS].itertuples(index=False, name=None))) if len(existing) else set()
    cache, missing = {}, []
    curve_path = directory / f"learning_curves_seed_{seed}.csv"
    curves = pd.read_csv(curve_path) if curve_path.exists() else pd.DataFrame()
    for fit, jobs in by_fit(seed, settings["core_seeds"], settings["other_seeds"], groups).items():
        # Fit once across groups and reuse its scores on all requested projections.
        work = {}
        for job in jobs:
            for split in job.splits:
                for neg in job.test_decoys:
                    for ratio in job.ratios:
                        frame = data.evaluation(split, neg, ratio)
                        for view, mask in targets(data, job, split, frame):
                            key = (job.group, fit.backend, fit.model, fit.context, fit.train_decoy,
                                   neg, split, ratio, view)
                            if key not in done:
                                work.setdefault((neg, split, ratio), []).append((key, mask))
        if not work:
            continue
        print(f"[seed {seed}] {fit.backend} {fit.model} {fit.train_decoy} {fit.context}", flush=True)
        val = data.evaluation("val", fit.train_decoy)
        history = ()
        try:
            if fit.backend == "zero":
                vs, scored = zero_scores(external_cfg, data, fit)
                selected, val_ap, n_train = None, None, 0
            elif fit.backend == "retrained":
                vs, scored, selected, val_ap, n_train, history = retrained_scores(
                    directory, data, fit, seed, settings["epochs"])
            else:
                score, vs, selected, val_ap, n_train, history = local_model(data, fit, seed, settings, device, cache)
                scored = None
        except ScoreUnavailable as exc:
            missing.append(dict(seed=seed, **asdict(fit), missing=str(exc)))
            continue
        except ModuleNotFoundError as exc:
            if fit.spec != "plm_lightgbm" or exc.name != "lightgbm":
                raise
            missing.append(dict(seed=seed, **asdict(fit), missing="Python package lightgbm"))
            continue
        if not np.isfinite(vs).all():
            raise ValueError(f"Nonfinite validation scores for {fit.model}")
        threshold = threshold_f1(val.label.to_numpy(), vs)
        if val_ap is None:
            from sklearn.metrics import average_precision_score
            val_ap = average_precision_score(val.label, vs)
        if scored is None:
            ids = np.unique(np.concatenate([data.evaluation(split, neg, ratio).source_row.to_numpy()
                                            for neg, split, ratio in work]))
            context = settings["contexts"][fit.context] if fit.context else None
            scored = pd.Series(score(data.dataset(data.df.loc[ids], context)), index=ids)
        for (neg, split, ratio), views in work.items():
            frame = data.evaluation(split, neg, ratio)
            values = scored.loc[frame.source_row].to_numpy()
            if not np.isfinite(values).all():
                raise ValueError(f"Nonfinite {split} scores for {fit.model}")
            identity = cohort_id(frame)
            metrics_by_view = {}
            for key, mask in views:
                view = key[-1]
                if view not in metrics_by_view:
                    metrics_by_view[view] = report_row(frame[mask], values[mask], threshold, settings["n_boot"])
                row = dict(zip(KEYS, key))
                row.update(seed=seed, cohort_id=identity, n_train=n_train, best_epoch=selected,
                           val_auprc=val_ap, threshold=threshold, **metrics_by_view[view])
                rows.append(row)
                done.add(key)
        if len(history):
            columns = ["backend", "model", "context", "train_decoy", "epoch"]
            current = pd.DataFrame([dict(backend=fit.backend, model=fit.model, context=fit.context,
                                         train_decoy=fit.train_decoy, epoch=epoch, val_auprc=ap)
                                    for epoch, ap in enumerate(history, start=1)])
            curves = pd.concat([curves, current], ignore_index=True).fillna({"context": ""})
            curves = curves.drop_duplicates(columns, keep="last")
            atomic_csv(curves, curve_path)
        atomic_csv(pd.DataFrame(rows), path)
    pending = directory / f"pending_seed_{seed}.json"
    pending.write_text(json.dumps(missing, indent=2) + "\n")
    return missing


def summarize(directory):
    paths = sorted(directory.glob("seed_*.csv"))
    if not paths:
        return
    results = pd.concat([pd.read_csv(path) for path in paths], ignore_index=True)
    atomic_csv(results, directory / "metrics.csv")
    group = results.groupby(KEYS, dropna=False, sort=False)
    stats = group.agg(n_seeds=("seed", "nunique"), n_pos=("n_pos", "first"), n_neg=("n_neg", "first"))
    for measure in (m for m in MEASURES if m in results):
        stats[measure] = group[measure].mean()
        stats[f"{measure}_sd"] = group[measure].std()
    stats = stats.reset_index()
    appendix = (stats.view != "all") | stats.split.isin(("ext_novel", "ext_known")) | stats.group.eq("n3")
    compact = (stats.test_decoy == "N2") & stats.group.isin(("baseline", "ablation", "ratio"))
    atomic_csv(stats[~appendix & ~compact], directory / "main.csv")
    atomic_csv(stats[~appendix & compact], directory / "n2.csv")
    atomic_csv(stats[appendix], directory / "appendix.csv")
