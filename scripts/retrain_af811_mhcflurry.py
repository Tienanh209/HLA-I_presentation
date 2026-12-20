"""Train the official MHCflurry 2.0 processing architecture on exported AF811 cohorts."""
import argparse
import random
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort_dir", type=Path, help="AF811 export directory for one seed and decoy")
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--epochs", type=int, required=True)
    parser.add_argument("--batch-size", type=int, default=256)
    args = parser.parse_args()
    if args.epochs < 1 or args.batch_size < 1:
        parser.error("--epochs and --batch-size must be positive")

    import tensorflow as tf
    from mhcflurry.class1_processing_neural_network import Class1ProcessingNeuralNetwork
    from mhcflurry.flanking_encoding import FlankingEncoding

    random.seed(args.seed)
    np.random.seed(args.seed)
    tf.random.set_seed(args.seed)
    directory = args.cohort_dir / "mhcflurry_ap"
    directory.mkdir(parents=True, exist_ok=True)
    train = pd.read_csv(args.cohort_dir / "train.csv", keep_default_na=False)
    val = pd.read_csv(args.cohort_dir / "val.csv", keep_default_na=False)
    model = Class1ProcessingNeuralNetwork(max_epochs=args.epochs, validation_split=0,
                                          early_stopping=False, minibatch_size=args.batch_size)

    def encode(df):
        return FlankingEncoding(df.peptide.tolist(), df.n_flank.tolist(), df.c_flank.tolist())

    enc_val = encode(val)

    def write_scores(df, scores, name):
        out = df[["row", "source_row"]].assign(score=np.asarray(scores).reshape(-1))
        path = directory / f"{name}.csv"
        tmp = path.with_suffix(".tmp")
        out.to_csv(tmp, index=False)
        tmp.replace(path)

    epoch, best_epoch, best_ap, best_weights = 0, None, -1.0, None

    def on_epoch():
        nonlocal epoch, best_epoch, best_ap, best_weights
        epoch += 1
        scores = np.atleast_1d(model.predict_encoded(enc_val, batch_size=args.batch_size))
        write_scores(val, scores, f"val_epoch_{epoch}")
        ap = average_precision_score(val.label, scores)
        if ap > best_ap:
            best_epoch, best_ap = epoch, ap
            best_weights = model.network().get_weights()

    model.fit(encode(train), train.label.to_numpy(np.float32), progress_callback=on_epoch, verbose=0)
    model.network().set_weights(best_weights)
    for split in ("test", "ext_test"):
        frame = pd.read_csv(args.cohort_dir / f"{split}.csv", keep_default_na=False)
        scores = np.empty(len(frame), dtype=float)
        for start in range(0, len(frame), 50_000):
            stop = min(start + 50_000, len(frame))
            scores[start:stop] = model.predict_encoded(encode(frame.iloc[start:stop]), batch_size=args.batch_size)
        write_scores(frame, scores, f"{split}_epoch_{best_epoch}")
    print(f"MHCflurry AP epoch {best_epoch} | val AUPRC {best_ap:.6f}")


if __name__ == "__main__":
    main()
