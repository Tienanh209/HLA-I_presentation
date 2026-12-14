# HLA-I_presentation

Dự đoán peptide có được trình diện bởi MHC lớp I (HLA-I) hay không.

## Bài toán & benchmark
- TODO: chốt phát biểu bài toán (nhị phân presentation / binding affinity / pan-allele hay per-allele).
- TODO: chốt metric chính (thường: AUROC, AUPR, PPV ở top-n%) và cách báo cáo (test tại epoch có valid tốt nhất, không dùng "best test").
- TODO: chốt benchmark so sánh (NetMHCpan-4.1, MHCflurry 2.0, ...) và cách chia train/valid/test.

## Data pipeline
1. TODO: nguồn data chưa chốt. Khi chốt thì thêm `scripts/download_data.sh` (tải về `data/raw/`).
2. `scripts/prepare_data.py`: raw → `data/processed/<ds>/` (parquet) + `splits/<mode>.json`.
   Thống kê → `results/data_inventory/<ds>_stats.json`.
3. Đọc `results/data_inventory/*` để biết data (số mẫu, số allele, phân bố độ dài, tỉ lệ dương/âm); không mở `data/`.

## Workflow
- Code local: `/Users/macos/Documents/biolab/HLA-I_presentation` (không nằm trong Google Drive for desktop).
- Đường đi của code: sửa ở Mac → commit → push GitHub (`Tienanh209/HLA-I_presentation`, private) → trên Colab chạy cell **1b (Sync code)** để kéo về `/content/drive/MyDrive/s1156052/HLA-I_presentation`.
  Vì vậy code mới chỉ tới Colab sau khi **push**: muốn người dùng chạy thì phải commit + (hỏi rồi) push trước.
- Cell 1b đọc token từ `.secrets/github_token` trong project trên Drive, `git fetch` + `reset --hard` theo `main`; không bao giờ in token.
  Token: fine-grained, chỉ repo này, quyền **Contents: Read-only**; lưu thành file text một dòng (không phải Google Docs). Mỗi project giữ token riêng.
- Người dùng chạy trên Colab Pro qua extension Colab cho VS Code. VS Code mở notebook **từ thư mục local** (kernel ở Colab), nên output được lưu vào `notebooks/*.ipynb` ở local: đọc output trực tiếp từ đó.
- 2 notebook:
  - `notebooks/data.ipynb` (runtime CPU): mount, sync, tải data, prepare_data, xem thống kê. Chỉ chạy lại khi đổi data/code xử lý.
  - `notebooks/train.ipynb` (GPU): mount, sync, Setup (pip + copy_data về /content/data), smoke test, train nohup, theo dõi, dừng.
- GitHub giữ lịch sử code. Google Drive (tài khoản Colab) lưu data, results, figures. Máy local không thấy `results/` và `figures/` trên Drive: dùng connector Google Drive, hoặc nhờ người dùng dán `tail` của train.log / metrics.csv / stats, hoặc gửi hình.

## Cấu trúc
- `src/`: utils.py (đường dẫn project, log, seed, checkpoint, git hash, `load_secret`, metric nhị phân: AUROC/AUPR/F1)
  - TODO: data.py (đọc parquet, DataLoader), model.py
- `scripts/`: prepare_data.py (khung, còn TODO đọc raw), copy_data.sh (data/processed → /content/data), plot.py (metrics.csv → figures/)
  - TODO: train.py
- `configs/*.yaml`, `data_sample/` (data giả, cùng cấu trúc data thật, dùng cho smoke test ở local)
- Mọi đường dẫn tương đối được tính từ thư mục project (`src.utils.project_path`).

## Quy tắc
1. Code chạy trên Colab qua `notebooks/data.ipynb` / `notebooks/train.ipynb`, do người dùng bấm chạy. Claude không chạy được GPU: khi cần chạy thì nói rõ **notebook nào, cell nào, tham số gì** (ví dụ: train.ipynb cell 4, `DATASET='...'`, `EXTRA='--max_steps 2000'`).
2. Trước khi nhờ người dùng chạy: test ở local bằng
   `~/.venvs/HLA-I_presentation/bin/python scripts/train.py --smoke_test`
   (venv nằm ngoài Drive; Mac Intel nên dùng torch 2.2.2 CPU + numpy<2, chỉ ở local).
   Đổi định dạng data thì sửa `data_sample/make_sample.py`, chạy nó rồi chạy lại lệnh prepare trong `data_sample/README.md`.
3. Logic đặt trong `.py`, không đặt trong notebook. Notebook chỉ gọi script.
4. Không đọc, không liệt kê sâu thư mục `data/`: Drive đang stream, đọc sẽ kéo data về máy. Chỉ dùng `data_sample/`.
5. Để biết kết quả: `tail` file `results/<run>/train.log`, đọc `results/<run>/metrics.csv`, xem hình trong `figures/`. Không đọc checkpoint.
6. Commit/push chỉ ở máy local; trên Colab chỉ có cell 1b chỉ đọc (fetch + reset). Commit sau mỗi thay đổi có ý nghĩa. Không commit data/, results/, figures/, .secrets/ (đã có trong .gitignore). Hỏi trước khi push.
   Notebook có output do người dùng chạy: trước khi commit, xoá output (`outputs=[]`, `execution_count=None`) để không đưa log vào git; đọc output trước khi xoá nếu cần.
7. GPU (Colab Pro, tính bằng compute units): **T4** để debug, **L4** để train thường, **A100** chỉ khi người dùng đồng ý. Xong việc thì nhắc người dùng chạy **Colab: Remove Server**.
8. Khóa API đọc từ `.secrets/` qua `src.utils.load_secret(NAME)` (file `.secrets/NAME` hoặc dòng `NAME=...` trong `.secrets/.env`). Colab Secrets không chạy trong VS Code. Không in ra, không commit khóa API.
