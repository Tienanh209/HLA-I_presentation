"""Experiment matrix for HLA-AF811."""
from dataclasses import dataclass


@dataclass(frozen=True)
class Fit:
    model: str
    backend: str
    train_decoy: str
    spec: str = ""
    context: str = ""


@dataclass(frozen=True)
class Job:
    fit: Fit
    group: str
    test_decoys: tuple
    splits: tuple
    ratios: tuple = (10,)
    core: bool = False


BENCHMARK = ("test", "ext_test", "ext_novel", "ext_known")
INTERNAL = ("test", "ext_novel")
DECOYS = ("N1", "N2")
ZERO = ("transhla", "mhcflurry_ap", "mhcflurry_a12", "netmhcpan_a12")
RETRAIN = ("transhla", "mhcrank", "mhcflurry_ap")
PLMS = ("esmc600m", "650M", "protbert", "prott5", "ankh", "amplify350m")
CLASSIFIERS = {
    "CNN": "vcnn", "BiLSTM": "vbilstm", "ConvNeXt1D": "vconvnext",
    "Transformer Encoder": "vtrans", "Graph Transformer": "gtrans",
    "GAT": "vgat1", "GATv2": "vgat",
}
MAIN = "egat!free#ctx~eflank=1"


def matrix():
    for neg in DECOYS:
        main = Fit("ProtFE-GAT", "torch", neg, MAIN, "esmc600m")
        benchmark = [main]
        benchmark += [Fit(tool, "zero", neg) for tool in ZERO]
        benchmark += [Fit(tool, "retrained", neg) for tool in RETRAIN]
        for fit in benchmark:
            yield Job(fit, "baseline", (neg,), BENCHMARK, core=True)
            yield Job(fit, "ratio", (neg,), BENCHMARK, (1, 20))
        yield Job(main, "ablation", (neg,), INTERNAL, core=True)
        yield Job(main, "cross_decoy", DECOYS, INTERNAL, core=True)
        yield Job(main, "length", (neg,), BENCHMARK)
        yield Job(main, "mixed", DECOYS, INTERNAL)
        for fit in (
            Fit("One-hot + LR", "classical", neg, "onehot_lr"),
            Fit("One-hot + EGAT", "torch", neg, "egat!free"),
            Fit("PLM protein + LR", "classical", neg, "plm_lr", "esmc600m"),
            Fit("PLM k-mer + EGAT", "torch", neg, "egat!free#ctx", "bare"),
            Fit("PLM protein + EGAT", "torch", neg, "egat!free#ctx", "esmc600m"),
            Fit("PLM protein + EGAT + node flank", "torch", neg, "egat!free#ctx~flank=1", "esmc600m"),
        ):
            yield Job(fit, "ablation", (neg,), INTERNAL, core=True)
    yield Job(Fit("ProtFE-GAT", "torch", "mixed", MAIN, "esmc600m"), "mixed", DECOYS, INTERNAL)
    for tag in PLMS:
        fit = Fit("ProtFE-GAT", "torch", "N1", MAIN, tag)
        yield Job(fit, "plm", ("N1",), INTERNAL)
    for name, arch in CLASSIFIERS.items():
        fit = Fit(name, "torch", "N1", f"{arch}!free#ctx~eflank=1", "esmc600m")
        yield Job(fit, "classifier", ("N1",), INTERNAL)
    yield Job(Fit("ProtFE-GAT", "torch", "N1", MAIN, "esmc600m"), "classifier", ("N1",), INTERNAL)
    for name, spec in (("RF", "plm_rf"), ("Linear SVM", "plm_svm"), ("LightGBM", "plm_lightgbm")):
        yield Job(Fit(name, "classical", "N1", spec, "esmc600m"), "classifier", ("N1",), INTERNAL)
    for neg in (*DECOYS, "N3"):
        fit = Fit("One-hot + EGAT", "torch", neg, "egat!free")
        yield Job(fit, "n3", (*DECOYS, "N3"), INTERNAL)


def by_fit(seed, core_seeds, other_seeds, groups=None):
    fits = {}
    for job in matrix():
        if groups is not None and job.group not in groups:
            continue
        seeds = core_seeds if job.core else other_seeds
        if (seed == 0 and job.fit.backend == "zero") or (seed in seeds and job.fit.backend != "zero"):
            fits.setdefault(job.fit, []).append(job)
    return fits
