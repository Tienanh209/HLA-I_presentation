# HLA-I_presentation

Dự đoán peptide có được trình diện bởi MHC lớp I (HLA-I) hay không.

Hiện tại repo mới có **khung hạ tầng**: code chạy trên Colab, data/results nằm trên Google Drive,
lịch sử code nằm trên GitHub. Phần data và model còn để TODO (xem `CLAUDE.md`).

## Cách làm việc

```
Mac (VS Code)  ──push──▶  GitHub (private)  ──cell 1b: fetch + reset──▶  Google Drive (Colab)
  sửa code, test CPU        lịch sử code                        chạy GPU, giữ data/results/figures
```

Code chỉ đi một chiều Mac → GitHub → Drive; **không sửa code trên Colab** (cell 1b `git reset --hard` sẽ ghi đè).

## Bắt đầu

1. Local: `python3 -m venv ~/.venvs/HLA-I_presentation && ~/.venvs/HLA-I_presentation/bin/pip install -r requirements.txt`
   (Mac Intel: thêm `torch==2.2.2` bản CPU và `numpy<2`.)
2. Trên Drive, tạo `MyDrive/s1156052/HLA-I_presentation/.secrets/github_token`: GitHub fine-grained token
   chỉ cho repo này, quyền **Contents: Read-only**, file text một dòng (không phải Google Docs).
3. Mở `notebooks/data.ipynb` (runtime CPU) trong VS Code qua extension Colab → chạy cell 1 (mount) và 1b (sync code).
4. `notebooks/train.ipynb` (GPU, T4 để debug / L4 để train) → cell 1, 1b, Setup, rồi train.
5. Xong việc: Command Palette → **Colab: Remove Server**.

## Thư mục

| Thư mục | Nội dung |
|---|---|
| `src/` | logic dùng chung (`utils.py`) và lớp thí nghiệm Stage 1 (`src/hla/`) |
| `scripts/` | `train.py`, `prepare_data.py`, `copy_data.sh`, `plot.py`, `data_pipeline/` (đóng băng) |
| `configs/` | cấu hình YAML |
| `notebooks/` | `data.ipynb` (CPU), `train.ipynb` (GPU) — chỉ gọi script |
| `data_sample/` | data giả, cùng cấu trúc data thật, để smoke test ở local |
| `data/`, `results/`, `figures/` | chỉ trên Drive, không vào git |
