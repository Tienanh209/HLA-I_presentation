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
