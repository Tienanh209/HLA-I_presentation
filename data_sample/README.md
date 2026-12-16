# data_sample/

Data **giả** (sinh ngẫu nhiên bằng `make_sample.py`), cùng cấu trúc với data thật, dùng cho smoke test ở local
(`scripts/train.py --smoke_test` đọc `data_sample/processed/`).

Dataset giả `sample`: 7.584 hàng, 15 allele (12 train + 3 allele giữ lại cho `allele_holdout`), 9-mer, có tín hiệu P2/P9 theo allele.

1. `python data_sample/make_sample.py` → `data_sample/raw/sample/{dataset.csv.gz, hla_prot.fasta, panel_allele_table.csv}`.
2. `python scripts/prepare_data.py --datasets sample --raw_dir data_sample/raw --out_dir data_sample/processed --inventory_dir results/data_inventory_sample`
   → `data_sample/processed/sample/{dataset.parquet, hla_prot.fasta, panel_allele_table.csv, splits/default.json}`.
3. `python scripts/train.py --smoke_test` (CPU, PLM giả `fake`, mọi thí nghiệm A–L, khoảng 25 giây).

Cột của `dataset` (giống data thật): `peptide, allele, label, neg_type (pos|N1|N2|N3), split (dev|conv_test|temporal|allele_holdout),
fold (dev: 1 train, 0 valid; còn lại -1), protein, protein_split, group_id, parent (peptide dương mà decoy đối chiếu), pmids,
n_studies, first_date, tier_pos_min`. `panel_allele_table.csv`: `allele, nn_allele, nn_dseq, neighbour_type (twin|intermediate|isolated)`.
Thay đổi định dạng data thật thì sửa `make_sample.py`, chạy lại 1–2.

`data_sample/` nhỏ nên **được commit** (khác với `data/`).

## sample_af (allele-free, 8-11-mer, có flank)

`python data_sample/make_sample_af.py` rồi `python scripts/prepare_data.py --datasets sample_af --raw_dir data_sample/raw --out_dir data_sample/processed --inventory_dir results/data_inventory_sample`.
6.100 hàng, 700 dương, cột như dataset v3 (`n_flank, c_flank, resolved, late, ext_known`), tách `dev`, `test`, `ext_test`. Dùng cho `python scripts/train.py --smoke_test_var`.
