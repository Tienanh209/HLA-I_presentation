# 9mers/: bản 9-mer (v1), lưu lại

Mọi thứ của bản đầu: dataset 9-mer, 37 allele, NEG_RATIO=20, thí nghiệm A đến T. Phần đang phát triển (dataset v2 8-11-mer, thí nghiệm K, mô hình mới) nằm ở gốc repo.

| Thư mục | Nội dung |
|---|---|
| `manuscript/` | bản thảo bài báo 9-mer (`main.tex`, `references.bib`, `figures/`, `manuscript.docx`, `build/main.pdf`) |
| `presentation/` | slide (`index.html`, `anim.js`, `assets/`) |
| `docs/`, `scripts/` | hình kiến trúc và sinh học (`make_*.py` ghi vào `docs/*.svg`; chạy từ thư mục `9mers/`) |
| `code/` | **bản chụp nguyên trạng mã v1** (commit `3c9ceaa`: src, scripts, notebooks, configs, data_sample). Tự chứa, `python scripts/train.py --smoke_test` chạy được từ `9mers/code/` |

Dữ liệu và kết quả của bản này nằm ngoài git, trên Drive: `datasets/final` (v1, 1:20), `results/` (các run stage1). Mã trong `code/` đọc chúng theo đường dẫn tương đối của chính nó, nên muốn chạy lại cần đặt `data/` và `results/` cạnh `code/`, hoặc checkout commit `3c9ceaa` ở gốc repo.
Không sửa `code/`: sửa ở gốc repo. Số liệu trong `manuscript/main.tex` lấy từ các run này.
