# data_pipeline/ (đã đóng băng)

Code thu thập và dựng dataset 9-mer, đã chạy xong trên Colab; giữ ở đây để truy vết, **không phải một phần của train/smoke test**.
Chạy từ thư mục này, theo thứ tự: `s1_collect.py` → `s2_proteins.py` → `s3_select.py` → `s3b_panel.py` → `s3c_kfold.py` → `s4_build.py` (tham số trong `config.py`).
`config.py` có `BASE` mặc định `/content/drive/MyDrive/s1156052/HLA-I_presentation` và đòi đường dẫn chứa `s1156052`; đầu ra nằm trong `<BASE>/datasets/`.

`s3b_panel.py` tạo `panel_allele_table.csv` (chạy sau s2, trước s3c); `s3c_kfold.py` chia k-fold theo cụm protein. Cả hai lấy từ Project "Epitodes".
`s8_figures.py` còn dùng tên mô hình cũ (`plm:xattn`...); sẽ cập nhật khi chốt kết quả.

Sang giai đoạn train, chỉ cần 3 file, đặt vào `data/raw/hla9mer_s2/` rồi chạy `scripts/prepare_data.py`:

| Đầu ra pipeline | Đích |
|---|---|
| `datasets/final/dataset.csv.gz` | `data/raw/hla9mer_s2/dataset.csv.gz` |
| `datasets/raw/hla_prot.fasta` | `data/raw/hla9mer_s2/hla_prot.fasta` |
| `datasets/final/panel/panel_allele_table.csv` | `data/raw/hla9mer_s2/panel_allele_table.csv` |

## Bản v2 (8-11-mer, nhiều allele, nguồn ngoài IEDB)

Dựng bằng `run_v2.py` (data.ipynb mục 1c), kết quả ở `datasets/interim_v2` và `datasets/final_v2`; bản v1 (`datasets/final`) giữ nguyên.
Không chạy lại s1: `s1b_external.py` chép đầu ra của s1 sang `interim_v2` rồi (nếu có) gộp nguồn ngoài (`EXTERNAL` trong `config.py`).

| Bước | File | Việc |
|---|---|---|
| s1b | `s1b_external.py` | nhập nguồn ngoài; báo cặp đã có trong IEDB và số dương IEDB mang đúng PMID (kiểm tra bài đó đã nằm trong IEDB chưa) |
| s2 | `s2_proteins.py` | như cũ (đã xử lý 8-11) |
| s3 | `s3_select.py` | `LENGTHS`, in bảng `[6.0]` (số allele theo ngưỡng); ngưỡng allele trong config là **tạm thời**, chốt sau khi đọc bảng |
| s3d | `s3d_panel_table.py` | bảng lân cận allele (twin / intermediate / isolated) cho thí nghiệm L |
| s4 | `s4_build.py` | decoy theo từng độ dài; lọc ligand lồng nhau (`NESTED_FILTER`); split `ext_test` |

Khác v1:
- Decoy cùng độ dài với dương mà nó đối chiếu; không là đoạn con của dương dài hơn, cũng không chứa dương ngắn hơn (cắt cụt ligand thường cũng là ligand).
- `ext_test` (nguồn vai trò `ext_test`): chỉ cặp (peptide, allele) chưa có trong IEDB, chỉ nằm trên protein thuộc tập test hoặc ngoài pool, peptide chưa xuất hiện ở dev. Không dùng để chọn panel, pool hay mô hình.
- Cột mới `length`. Dựng lại v1: `make_cfg(**V1_OVERRIDES)`.
- Chưa kiểm trên dữ liệu thật: chỉ chạy thử bằng dữ liệu tổng hợp (0 lỗi kiểm tra). Số allele, kích thước tập, độ lớn dataset chỉ biết sau khi chạy trên Colab.

## Bản v3, ALLELE-FREE (peptide có được HLA-I người trình diện không)

Bài toán: mô hình chỉ nhận peptide, không nhận allele. Nhãn dương là peptide được rửa ra từ HLA-I người, kể cả bản ghi "HLA class I"
chưa gán allele (v2 bỏ các bản ghi này; chúng là hơn một nửa số peptide dương). Chạy `run_v2.py --steps s3af s4af --set VERSION=_v3`;
đọc thẳng `datasets/interim` của v1 (không cần s1b, s2), ra `datasets/final_v3/dataset.csv.gz`.

| Bước | File | Việc |
|---|---|---|
| s3af | `s3_select_af.py` | gộp thành MỘT dòng cho mỗi peptide; gắn protein, group, flank 5 acid amin hai đầu; chia train/val/test theo cụm protein; protein test là MỘT tập `test`, cột `late` (first_date > T) tách phần cũ / mới (`test_pre`, `test_post` ở mã đọc) |
| s4af | `s4_build_af.py` | decoy cùng độ dài, CÓ flank lấy từ cửa sổ proteome của chính nó (không thì mô hình phân biệt bằng việc có flank); `NEG_RATIO_TRAIN` cho train, `NEG_RATIO_EVAL` cho val và test; `ext_test` từ `AF_EXTERNAL` (chỉ cần cột peptide) |

Cột `allele` = "ANY". Không có panel allele, allele holdout, LOAO. `ext_test`: peptide không có trong IEDB người, nằm trên protein thuộc test hoặc ngoài pool, chưa xuất hiện ở dev.
Mới chỉ chạy thử bằng dữ liệu tổng hợp (0 lỗi kiểm tra); chạy thật trên Colab, xem data.ipynb hoặc `colab` CLI.
