"""Persist the sampled AF811 cohorts without duplicating parquet or embedding rows."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

from .af811_data import DATA_SEED, DECOYS, cohort_id


def source_digest(path):
    with Path(path).open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
        return digest.hexdigest()


def identity(data):
    return {
        "version": 1,
        "source_sha256": source_digest(Path(data.cfg.ds_dir) / "dataset.parquet"),
        "decoy_convention": data.convention,
        "sampling_seed": DATA_SEED,
    }


def key(split, decoy, ratio, seed=None):
    return f"{split}_{decoy}_r{ratio}" + (f"_seed{seed}" if seed is not None else "")


def prepare_cohorts(directory, data, settings):
    directory.mkdir(parents=True, exist_ok=True)
    manifest = identity(data)
    specs = [("val", decoy, 10, None) for decoy in (*DECOYS, "mixed")]
    for split in ("test", "ext_novel", "ext_known"):
        specs.extend((split, decoy, ratio, None) for decoy in DECOYS[:2] for ratio in (1, 10, 20))
    specs.extend((split, "N3", 10, None) for split in ("test", "ext_novel"))
    for seed in sorted(set(settings["core_seeds"]) | set(settings["other_seeds"])):
        types = (*DECOYS, "mixed") if seed in settings["other_seeds"] else DECOYS[:2]
        specs.extend(("train", decoy, 5, seed) for decoy in types)
    inventory = {}
    for split, decoy, ratio, seed in specs:
        frame = data.training(decoy, seed) if split == "train" else data.evaluation(split, decoy, ratio)
        name = key(split, decoy, ratio, seed)
        tmp = directory / f"{name}.tmp"
        frame[["source_row"]].to_parquet(tmp, index=False)
        tmp.replace(directory / f"{name}.parquet")
        n_pos = int(frame.label.sum())
        inventory[name] = {"n_pos": n_pos, "n_neg": len(frame) - n_pos, "cohort_id": cohort_id(frame)}
        print(f"{name}: {n_pos:,} positives, {len(frame) - n_pos:,} negatives", flush=True)
    manifest["cohorts"] = inventory
    tmp = directory / "manifest.tmp"
    tmp.write_text(json.dumps(manifest, indent=2) + "\n")
    tmp.replace(directory / "manifest.json")


def load_cohorts(directory, data):
    manifest = json.loads((directory / "manifest.json").read_text())
    if any(manifest.get(field) != value for field, value in identity(data).items()):
        raise ValueError(f"{directory} was prepared for a different parquet or decoy convention")

    def load(split, decoy, ratio, seed=None):
        name = key(split, decoy, ratio, seed)
        if name not in manifest["cohorts"]:
            raise ValueError(f"Cohort {name} is missing from {directory}. Run prepare for the current configuration.")
        rows = pd.read_parquet(directory / f"{name}.parquet").source_row.to_numpy()
        frame = data.df.loc[rows]
        if cohort_id(frame) != manifest["cohorts"][name]["cohort_id"]:
            raise ValueError(f"Cohort {name} failed its row-integrity check")
        return frame

    data.load_cohort = load
