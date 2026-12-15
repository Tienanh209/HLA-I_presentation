"""Sinh data GIẢ cùng định dạng với đầu ra của pipeline thu thập (dataset.csv.gz + panel_allele_table.csv + hla_prot.fasta).

  python data_sample/make_sample.py            -> data_sample/raw/sample/
  python scripts/prepare_data.py --datasets sample --raw_dir data_sample/raw --out_dir data_sample/processed \
      --inventory_dir results/data_inventory_sample

Nhãn có tín hiệu thật (mỗi allele ưa một residue ở P2 và P9) để smoke test không toàn nhiễu. Kết quả không có ý nghĩa khoa học.
"""
import gzip
import random
from pathlib import Path

import numpy as np
import pandas as pd

AA = "ACDEFGHIKLMNPQRSTVWY"
POS34 = [7, 9, 24, 45, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84, 95, 97, 99, 114, 116, 118,
         143, 147, 150, 152, 156, 158, 159, 163, 167, 171]
OUT = Path(__file__).resolve().parent / "raw" / "sample"

# (allele, số dương dev, nhóm) ; "twin" = chuỗi rãnh gần như trùng allele đứng trước nó
ALLELES = [("HLA-A*02:01", 160, None), ("HLA-A*02:06", 90, "HLA-A*02:01"), ("HLA-A*24:02", 140, None),
           ("HLA-A*11:01", 120, None), ("HLA-A*01:01", 110, None), ("HLA-B*07:02", 140, None),
           ("HLA-B*35:01", 100, None), ("HLA-B*35:03", 80, "HLA-B*35:01"), ("HLA-B*15:01", 100, None),
           ("HLA-B*08:01", 90, None), ("HLA-C*07:01", 100, None), ("HLA-C*04:01", 90, None)]
HOLDOUT = [("HLA-B*27:05", 40), ("HLA-B*44:03", 40), ("HLA-A*29:02", 40)]
NEG_PER_TYPE = 1


def main(seed=7):
    rnd, rng = random.Random(seed), np.random.default_rng(seed)
    OUT.mkdir(parents=True, exist_ok=True)

    # ---- fasta HLA giả: GSHSMRY ở vị trí 24, 365 aa ----
    base = {}
    for a in [x[0] for x in ALLELES] + [x[0] for x in HOLDOUT]:
        base[a] = [rnd.choice(AA) for _ in range(365)]
        for i, c in enumerate("GSHSMRY"):
            base[a][24 + i] = c
    for a, n, twin in ALLELES:
        if twin:                                    # twin: đổi 1-2 vị trí rãnh so với allele gốc
            s = list(base[twin])
            for p in rnd.sample(POS34[3:], 2):
                s[24 + p - 1 - 0] = rnd.choice(AA)
            base[a] = s
    with open(OUT / "hla_prot.fasta", "w") as f:
        for i, (a, s) in enumerate(base.items()):
            f.write(f">HLA:HLA{i:05d} {a.replace('HLA-', '')}:01:01 365 bp\n{''.join(s)}\n")

    # ---- proteome giả ----
    prots = {f"P{i:05d}": "".join(rnd.choice(AA) for _ in range(300)) for i in range(120)}
    pids = list(prots)
    pref = {a: (rnd.choice("LMVIA"), rnd.choice("LVFYIM")) for a in base}      # (P2, P9) ưa thích

    def positive(allele, pid):
        s = prots[pid]
        i = rnd.randrange(len(s) - 9)
        p = list(s[i:i + 9])
        p[1], p[8] = pref[allele]
        for j in (0, 2, 3, 4, 5, 6, 7):             # giữ vài vị trí khác ngẫu nhiên
            p[j] = rnd.choice(AA) if rnd.random() < .3 else p[j]
        return "".join(p)

    def decoys(pep, allele, pid):
        out = []
        for _ in range(NEG_PER_TYPE):
            s = prots[pid]
            out.append(("N1", "".join(rnd.choice(AA) for _ in range(9))))
            i = rnd.randrange(len(s) - 9)
            out.append(("N2", s[i:i + 9]))
            q = list(pep)
            rnd.shuffle(q)
            out.append(("N3", "".join(q)))
        return out

    dates = ["2016-05-01", "2018-03-01", "2020-07-01", "2021-02-01", "2022-09-01"]
    rows, seen = [], set()

    def add(allele, n, split, fold_fn, dfn, pmid_pool, ptrain):
        k = 0
        while k < n:
            pid = rnd.choice(pids)
            pep = positive(allele, pid)
            if (pep, allele) in seen:
                continue
            seen.add((pep, allele))
            k += 1
            pmid = str(rnd.choice(pmid_pool))
            fold = fold_fn(k)
            common = dict(allele=allele, split=split, fold=fold, protein=pid, protein_split=ptrain,
                          n_studies=1, first_date=dfn(), tier_pos_min=1, group_id=int(pid[1:]))
            rows.append(dict(peptide=pep, label=1, neg_type="pos", parent=np.nan, pmids=pmid, **common))
            for nt, dp in decoys(pep, allele, pid):
                rows.append(dict(peptide=dp, label=0, neg_type=nt, parent=pep, pmids=np.nan, **common))

    studies = [30000000 + i for i in range(14)]
    for a, n, _ in ALLELES:
        add(a, n, "dev", lambda k: 0 if k % 5 == 0 else 1, lambda: rnd.choice(dates[:4]), studies, "train")
        add(a, 30, "conv_test", lambda k: -1, lambda: rnd.choice(dates[:4]), studies, "test")
        add(a, 8, "temporal", lambda k: -1, lambda: "2024-06-01", studies, "test")
    for a, n in HOLDOUT:
        add(a, n, "allele_holdout", lambda k: -1, lambda: rnd.choice(dates[:4]), studies, "test")

    df = pd.DataFrame(rows)
    df["n_studies"] = df["n_studies"].astype(float)
    df = df.sample(frac=1, random_state=seed).reset_index(drop=True)
    cols = ["peptide", "allele", "label", "neg_type", "protein_split", "protein", "group_id", "parent", "pmids",
            "n_studies", "first_date", "tier_pos_min", "split", "fold"]
    with gzip.open(OUT / "dataset.csv.gz", "wt") as f:
        df[cols].to_csv(f, index=False)

    # ---- panel_allele_table.csv: lớp lân cận theo d_seq của pseudosequence ----
    ps = {a: "".join(base[a][24 + p - 1] for p in POS34) for a in base}      # cùng quy ước start+p-1 với data.py
    names = [a for a, _, _ in ALLELES]
    rec = []
    for a in names:
        d = {b: sum(x != y for x, y in zip(ps[a], ps[b])) for b in names if b != a}
        nn = min(d, key=d.get)
        rec.append(dict(allele=a, nn_allele=nn, nn_dseq=d[nn],
                        neighbour_type="twin" if d[nn] <= 2 else "isolated" if d[nn] >= 6 else "intermediate"))
    pd.DataFrame(rec).to_csv(OUT / "panel_allele_table.csv", index=False)
    print(f"{len(df):,} hàng, {df.allele.nunique()} allele -> {OUT}")


if __name__ == "__main__":
    main()
