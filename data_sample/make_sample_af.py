"""Sinh data GIẢ allele-free, 8-11-mer, có flank 5 aa (cùng định dạng dataset v3) cho smoke test độ dài biến thiên.

  python data_sample/make_sample_af.py            -> data_sample/raw/sample_af/
  python scripts/prepare_data.py --datasets sample_af --raw_dir data_sample/raw --out_dir data_sample/processed \
      --inventory_dir results/data_inventory_sample
  python scripts/train.py --smoke_test_var
  python scripts/build_ctx.py --dataset_dir data_sample/processed/sample_af --fasta data_sample/raw/sample_af/proteome.fasta
  python scripts/embed_proteins.py --ctx_dir data_sample/processed/sample_af/ctx --fake
  python scripts/train.py --smoke_test_ctx

Tín hiệu thật: hai motif neo (P2, PΩ ở đầu C) nên mô hình phải biết vị trí tính từ cả hai đầu. Kết quả không có ý nghĩa khoa học.
"""
import gzip
import random
from pathlib import Path

import pandas as pd

AA = "ACDEFGHIKLMNPQRSTVWY"
OUT = Path(__file__).resolve().parent / "raw" / "sample_af"
MOTIFS = [("LM", "VL"), ("RK", "YF")]            # (P2, PΩ) ưa thích


def main(seed=11):
    rnd = random.Random(seed)
    OUT.mkdir(parents=True, exist_ok=True)
    prots = {f"P{i:05d}": "".join(rnd.choice(AA) for _ in range(300)) for i in range(160)}
    pids = list(prots)

    def window(pid, n, i=None):
        s = prots[pid]
        i = rnd.randrange(5, len(s) - n - 5) if i is None else i      # cách hai đầu protein >= 5 để đủ flank
        return s[i:i + n], s[i - 5:i], s[i + n:i + n + 5]

    def positive(pid):
        """Cửa sổ THẬT của protein có motif neo (P2, PΩ) hợp lệ: như dữ liệu thật, peptide nằm đúng trong protein nguồn."""
        while True:
            n = rnd.choice([8, 9, 9, 9, 10, 10, 11])
            pep, nf, cf = window(pid, n)
            if any(pep[1] in m[0] and pep[-1] in m[1] for m in MOTIFS):
                return pep, nf, cf

    rows, seen = [], set()

    def add(n_pos, split, fold_fn, per_type, ptrain, late_fn=lambda k: 0, known_fn=lambda k: 0):
        k = 0
        while k < n_pos:
            pid = rnd.choice(pids)
            pep, nf, cf = positive(pid)
            if pep in seen:
                continue
            seen.add(pep)
            k += 1
            common = dict(allele="ANY", split=split, fold=fold_fn(k), protein=pid, protein_split=ptrain, n_studies=1,
                          first_date="2024-06-01" if late_fn(k) else "2019-01-01", tier_pos_min=1, group_id=int(pid[1:]),
                          resolved=0, late=late_fn(k), ext_known=known_fn(k))
            rows.append(dict(peptide=pep, label=1, neg_type="pos", parent=None, pmids=str(30000000 + k % 7),
                             n_flank=nf, c_flank=cf, **common))
            for _ in range(per_type):
                other = rnd.choice(pids)
                d1, f1, g1 = window(other, len(pep))                        # N1: cửa sổ cùng độ dài ở protein khác
                d2, f2, g2 = window(pid, len(pep))                          # N2: cùng protein
                q = list(pep)
                rnd.shuffle(q)                                              # N3: xáo trộn, giữ flank của dương
                for nt, dp, a, b, src in (("N1", d1, f1, g1, other), ("N2", d2, f2, g2, pid), ("N3", "".join(q), nf, cf, pid)):
                    rows.append(dict(peptide=dp, label=0, neg_type=nt, parent=pep, pmids=None, n_flank=a, c_flank=b,
                                     **dict(common, protein=src)))              # N1: protein của chính cửa sổ (như v3)

    add(500, "dev", lambda k: 0 if k % 5 == 0 else 1, 2, "train")
    add(120, "test", lambda k: -1, 4, "test", late_fn=lambda k: int(k % 3 == 0))
    add(80, "ext_test", lambda k: -1, 4, "test", known_fn=lambda k: int(k % 2 == 0))
    with open(OUT / "proteome.fasta", "w") as f:                       # định dạng UniProt: >sp|mã|tên
        for pid, seq in prots.items():
            f.write(f">sp|{pid}|{pid}_SAMPLE\n{seq}\n")
    df = pd.DataFrame(rows).sample(frac=1, random_state=seed).reset_index(drop=True)
    cols = ["peptide", "allele", "label", "neg_type", "protein_split", "protein", "group_id", "parent", "pmids", "n_studies",
            "first_date", "tier_pos_min", "split", "fold", "n_flank", "c_flank", "resolved", "late", "ext_known"]
    with gzip.open(OUT / "dataset.csv.gz", "wt") as f:
        df[cols].to_csv(f, index=False)
    print(f"{len(df):,} hàng ({int(df.label.sum())} dương), độ dài {sorted(df.peptide.str.len().unique())} -> {OUT}")


if __name__ == "__main__":
    main()
