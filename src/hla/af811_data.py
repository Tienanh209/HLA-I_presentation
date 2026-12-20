"""Fixed HLA-AF811 cohorts derived from the archived decoy pool."""
from __future__ import annotations

import hashlib
import re
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc

from .data import Data

DATA_SEED = 20260101
DECOYS = ("N1", "N2", "N3")
EVAL_SPLITS = ("test", "ext_test", "ext_novel", "ext_known")


def stratified(frame, n, seed):
    """Sample without replacement with proportional source-protein quotas."""
    if n < 0 or n > len(frame):
        raise ValueError(f"Requested {n:,} rows from a pool of {len(frame):,}")
    if n == len(frame):
        return frame
    rng = np.random.default_rng(seed)
    code, _ = pd.factorize(frame.protein, sort=True)
    if (code < 0).any():
        raise ValueError("Missing source protein")
    counts = np.bincount(code)
    quota, remainder = np.divmod(counts * n, len(frame))
    order = np.lexsort((rng.random(len(counts)), -remainder))
    quota[order[: n - quota.sum()]] += 1
    shuffled = rng.permutation(len(frame))
    by_protein = shuffled[np.argsort(code[shuffled], kind="stable")]
    starts = np.repeat(np.cumsum(counts) - counts, counts)
    keep = np.arange(len(frame)) - starts < quota[code[by_protein]]
    return frame.iloc[np.sort(by_protein[keep])]


class AF811Data(Data):
    af811_protocol = True

    def __init__(self, ds_dir, convention="legacy", log=print):
        self.convention = convention
        self.load_cohort = None
        cfg = SimpleNamespace(ds_dir=str(ds_dir), dataset=Path(ds_dir).name, ctx_dir=None,
                              var_input=True, lengths=[8, 9, 10, 11], cache_rows=None, train_neg="N1")
        super().__init__(cfg, log)
        df = self.df
        required = {"protein", "parent", "ext_known", "n_flank", "c_flank"}
        if (missing := required.difference(df.columns)) or set(df.allele) != {"ANY"}:
            raise ValueError(f"Expected allele-free pool with source metadata. Missing columns: {sorted(missing)}")
        if "decoy_convention" in df and set(df.decoy_convention) != {convention}:
            raise ValueError("Configured decoy convention disagrees with the stored pool convention")
        if convention == "legacy":
            df["neg_type"] = df.neg_type.replace({"N1": "N2", "N2": "N1"})
        elif convention != "same-source-n1":
            raise ValueError(f"Unknown decoy convention {convention}")
        if df.protein.isna().any():
            raise ValueError("Every row needs a source protein for stratification and bootstrap")
        positives = df[df.label == 1].set_index("peptide", verify_integrity=True)
        decoys = df.loc[df.label == 0, ["protein", "neg_type", "parent"]]
        parents = pc.index_in(pa.array(decoys.parent), value_set=pa.array(positives.index))
        if parents.null_count:
            raise ValueError("Decoy references a missing positive")
        if not (((df.neg_type == "pos") == (df.label == 1)).all()
                and set(df.neg_type).issubset({"pos", *DECOYS})):
            raise ValueError("Inconsistent pool labels or decoy types")
        sources = pa.array(positives.protein)
        same = pc.equal(pa.array(decoys.protein), pc.take(sources, parents)).to_numpy(zero_copy_only=False)
        valid = (decoys.neg_type == "N3") | ((decoys.neg_type == "N1") == same)
        self.log(f"Decoy/source consistency: dropped {int((~valid).sum()):,} rows")
        # Keep parquet row IDs so old embedding indexes remain compatible.
        eligible = np.ones(len(df), dtype=bool)
        eligible[decoys.index[~valid]] = False
        self.df = self._disjoint(df, eligible).set_index("source_row", drop=False)
        ext = positives[positives.split == "ext_test"]
        if ext.empty or set(ext.ext_known) != {False, True}:
            raise ValueError("Expected both ext_novel and ext_known in the AF811 pool")
        if "pride_projects" in ext:
            tags = ext.pride_projects.fillna("").astype(str)
        else:
            tags = ext.pmids.fillna("").astype(str) if "pmids" in ext else pd.Series("", index=ext.index)
        self.projects = tags.map(lambda s: tuple(sorted(set(re.findall(r"PXD\d+", s.upper())))))
        if not self.projects[~ext.ext_known.astype(bool)].map(bool).all():
            raise ValueError("Every ext_novel positive needs a PRIDE accession in pride_projects or pmids")

    def _disjoint(self, df, eligible):
        """Keep positive split assignments and resolve overlap in decoy-only proteins."""
        parts = {
            "train": (df.split == "dev") & (df.fold == 1),
            "val": (df.split == "dev") & (df.fold == 0),
            "heldout": df.split.isin(("test", "ext_test")),
        }
        names = ("heldout", "val", "train")
        claims = {name: set(df.loc[parts[name] & df.label.eq(1), "protein"]) for name in names}
        if sum(map(len, claims.values())) != len(set.union(*claims.values())):
            raise ValueError("A positive source protein occurs in more than one train/val/held-out partition")
        repeated = df.peptide.duplicated(keep=False)
        peptides = set(df.loc[repeated & df.label.eq(1), "peptide"])
        keep = np.zeros(len(df), dtype=bool)
        for name in names:
            other = set.union(*(claims[n] for n in names if n != name))
            part = df.loc[eligible & parts[name], ["label", "peptide", "protein", "split"]]
            use = part.label.eq(1) | (~part.protein.isin(other) & ~part.peptide.isin(peptides))
            if name == "heldout":
                internal = set(part.loc[use & part.split.eq("test") & repeated.loc[part.index], "peptide"])
                use &= ~(part.split.eq("ext_test") & part.peptide.isin(internal) & part.label.eq(0))
            part = part[use]
            claims[name].update(part.protein)
            peptides.update(part.loc[repeated.loc[part.index], "peptide"])
            keep[part.index.to_numpy()] = True
        self.log(f"Split isolation: dropped {eligible.sum() - keep.sum():,} decoys with overlapping source protein or peptide")
        return df[keep]

    @lru_cache(maxsize=8)
    def offsets(self, context):
        starts = np.load(Path(self.cfg.ds_dir) / context / "ctx_start.npy", mmap_mode="r")
        if starts.shape != (self.source_row_count,):
            raise ValueError(f"{context}: ctx_start.npy must align with the source parquet")
        return starts

    def dataset(self, frame, context=None):
        d = self._dataset(frame)
        if context:
            d.S = self.offsets(context)[frame.source_row.to_numpy()].astype(np.int64)
            if (d.S < 0).any():
                raise ValueError(f"{context} is missing {int((d.S < 0).sum()):,} cohort rows")
        return d

    @lru_cache(maxsize=32)
    def pool(self, split):
        df = self.df
        if split in ("train", "val"):
            return df[(df.split == "dev") & (df.fold == (1 if split == "train" else 0))]
        if split in ("ext_known", "ext_novel"):
            ext = df[df.split == "ext_test"]
            return ext[ext.ext_known.astype(bool) == (split == "ext_known")]
        return df[df.split == split]

    @lru_cache(maxsize=4)
    def training(self, decoy, seed):
        if self.load_cohort:
            return self.load_cohort("train", decoy, 5, seed)
        pool = self.pool("train")
        pos = pool[pool.label == 1]
        n = min(len(pos), *(int((pool.neg_type == t).sum()) // 5 for t in DECOYS[:2]))
        if decoy == "N3":
            n = min(n, int((pool.neg_type == "N3").sum()) // 5)
        if not n:
            raise ValueError(f"Empty train cohort for {decoy}")
        pos = stratified(pos, n, seed)
        neg = self._negatives(pool, decoy, 5 * n, seed)
        return pd.concat([pos, neg]).sample(frac=1, random_state=seed)

    def _negatives(self, pool, decoy, n, seed):
        if decoy != "mixed":
            return stratified(pool[pool.neg_type == decoy], n, seed)
        a, b = (pool[pool.neg_type == t] for t in DECOYS[:2])
        a = stratified(a, (n + 1) // 2, seed)
        b = stratified(b[~b.peptide.isin(a.peptide)], n // 2, seed)
        return pd.concat([a, b])

    def archive(self, split, decoy):
        pool = self.pool(split)
        return pool[pool.neg_type.isin(("pos", decoy))]

    @lru_cache(maxsize=48)
    def evaluation(self, split, decoy, ratio=10):
        if split == "ext_test":
            return pd.concat([self.evaluation(s, decoy, ratio) for s in ("ext_novel", "ext_known")])
        if self.load_cohort:
            return self.load_cohort(split, decoy, ratio)
        if split not in ("val", "test", "ext_novel", "ext_known"):
            raise ValueError(f"Unknown evaluation split {split}")
        if ratio not in (1, 10, 20) or (split == "val" and ratio != 10):
            raise ValueError(f"Unsupported ratio 1:{ratio} for {split}")
        pool = self.pool(split)
        pos = pool[pool.label == 1]
        if pos.empty:
            raise ValueError(f"No positives in {split}")
        if ratio > 1:
            # A common positive cohort controls N1/N2 comparisons even when a pool is exhausted.
            types = DECOYS if decoy == "N3" else DECOYS[:2]
            count = min(len(pos), *(int((pool.neg_type == t).sum()) // ratio for t in types))
            pos = stratified(pos, count, DATA_SEED)
        if ratio == 1:
            base = self.evaluation(split, decoy, 10)
            pos = base[base.label == 1]
        else:
            base = pool
        try:
            negatives = self._negatives(base, decoy, ratio * len(pos), DATA_SEED)
        except ValueError as exc:
            raise ValueError(f"{split}/{decoy} at 1:{ratio}: {exc}") from exc
        if pos.empty or negatives.empty:
            raise ValueError(f"No two-class 1:{ratio} cohort for {split}/{decoy}")
        return pd.concat([pos, negatives]).sort_index()

    def appendix_views(self, frame, split):
        if split == "ext_novel":
            parent = frame.peptide.where(frame.label == 1, frame.parent)
            projects = parent.map(self.projects)
            for project in sorted({project for tags in projects for project in tags}):
                yield f"pride:{project}", projects.map(lambda tags: project in tags).to_numpy()


def cohort_id(frame):
    columns = ["source_row", "peptide", "protein", "label", "n_flank", "c_flank"]
    values = pd.util.hash_pandas_object(frame[columns], index=False).to_numpy()
    return hashlib.sha256(values.tobytes()).hexdigest()
