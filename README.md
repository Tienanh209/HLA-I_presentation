# HLA-I Presentation

HLA-AF811 đánh giá dự đoán trình diện HLA-I trên peptide người dài 8–11 residue. Pipeline dùng các tập chia theo protein nguồn và đánh giá ngoài trên PRIDE.

```bash
python scripts/af811.py plan
python scripts/af811.py prepare --data-dir /content/data
python scripts/af811.py audit --data-dir /content/data
python scripts/af811.py run --data-dir /content/data --quick --groups ablation
```

Điểm vào hiện tại là [scripts/af811.py](scripts/af811.py), với [cấu hình AF811](configs/af811.yaml). [Quy trình HLA-AF811](docs/af811.md) hướng dẫn chuẩn bị dữ liệu, embedding, baseline và đọc kết quả. [Dataset v3 lưu trữ](docs/dataset_v3.md) mô tả nguồn dữ liệu và số liệu trước khi chuyển giao thức.

`--quick` chạy 10 epoch và mặc định dùng seed 1. Benchmark đầy đủ yêu cầu chọn `--epochs` sau khi xem đường AUPRC trên validation.

Cài các gói trong `requirements.txt` và chọn bản PyTorch phù hợp với thiết bị. Dataset và embedding đầy đủ nằm ngoài Git. Các notebook hiện có hỗ trợ mount Drive và thiết lập runtime.
