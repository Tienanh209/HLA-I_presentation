# data_sample/

Data **giả** (sinh ngẫu nhiên bằng `make_sample.py`), cùng cấu trúc với data thật, dùng cho smoke test ở local
(`scripts/train.py --smoke_test` đọc `data_sample/processed/`).

Chưa có nội dung: nguồn data thật chưa chốt. Khi chốt xong thì:

1. Viết `make_sample.py` sinh `data_sample/raw/<nguồn>/...` theo đúng định dạng raw thật (vài chục mẫu là đủ).
2. Chạy `python data_sample/make_sample.py`.
3. Chạy prepare trên data giả, ví dụ:
   `python scripts/prepare_data.py --datasets <ds> --raw_dir data_sample/raw --out_dir data_sample/processed --inventory_dir results/data_inventory_sample`
4. Mô tả ở đây từng file và ý nghĩa, để biết data thật trông như thế nào mà không phải mở `data/`.

`data_sample/` nhỏ nên **được commit** (khác với `data/`).
