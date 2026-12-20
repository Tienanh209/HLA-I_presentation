# HLA-I_presentation

Dự đoán peptide có được trình diện bởi MHC lớp I (HLA-I) hay không. Benchmark hiện tại dùng `configs/af811.yaml` và `scripts/af811.py`. Phần Stage 1 bên dưới mô tả pipeline lưu trữ.

## Bài toán & benchmark

- TODO: chốt phát biểu bài toán (nhị phân presentation / binding affinity / pan-allele hay per-allele).
- TODO: chốt metric chính (thường: AUROC, AUPR, PPV ở top-n%) và cách báo cáo (test tại epoch có valid tốt nhất, không dùng "best test").
- TODO: chốt benchmark so sánh (NetMHCpan-4.1, MHCflurry 2.0, ...) và cách chia train/valid/test.

## Data pipeline

1. Data đã thu thập bằng pipeline đóng băng `scripts/data_pipeline/` (xem README ở đó), đầu ra nằm trong `datasets/` trên Drive
   (`datasets/final`: 37 allele, 20.439 dương; `datasets/final_v1_15alleles`: bản cũ 15 allele, không dùng cho Stage 1).
   **NEG_RATIO = 10** decoy mỗi loại (N1/N2/N3) trên mỗi dương; đối chiếu với công cụ đã công bố làm sau.
   Bản dựng đầu dùng 10 (628.709 hàng): `s4_build.py` tự lưu thành `datasets/final/dataset_neg10.csv.gz`; kết quả cũ trong `results/runs/stage1*` thuộc bản 1:10, không trộn với kết quả 1:20 (dùng `run_name` mới).
   Dựng lại bằng data.ipynb mục 1c (chỉ chạy `s4_build.py`). Bản 1:20 đã dựng (14/12): 1.227.194 hàng, 37 allele, 20.439 dương (cùng dương và cùng chia tập như bản 1:10), 0 lỗi kiểm tra.
   Lưu ý: tập `temporal` chỉ có khoảng 15 decoy mỗi loại trên mỗi dương (chance 0.063, không phải 0.048); bản 1:10 cũng thiếu tương tự (chưa chẩn đoán nguyên nhân).
   `scripts/stage_raw_data.py` (data.ipynb) copy `dataset.csv.gz`, `hla_prot.fasta`, `panel_allele_table.csv` vào `data/raw/hla9mer_s2/`. Không có `download_data.sh`.
   **Dataset v2** (đã dựng 16/12/2026 trên Colab, chưa dùng nguồn ngoài nên chưa có `ext_test`): 8-11-mer, 82 allele, 104.924 dương, 6.329.268 hàng (NEG_RATIO=20, 2000/400/600 protein), 0 lỗi kiểm tra; dựng bằng `scripts/data_pipeline/run_v2.py` (data.ipynb mục 1c),
   ra `datasets/final_v2` (v1 không bị đổi), staging thành `data/raw/hla811_v2`. Mô hình hiện tại chỉ nhận 9-mer (`Config.lengths=[9]` lọc từ v2; giá trị khác bị chặn ở `validate`).
   **Hướng hiện tại: ALLELE-FREE** (chốt 16/12/2026): mô hình chỉ nhận peptide, dự đoán "có được HLA-I người trình diện không". Dataset v3 ĐÃ DỰNG (16/12/2026, `data/processed/hla_af_v3` trên Drive: 4.966.136 hàng, 170.446 dương, 8-11-mer, train 109.253 / val 15.501 / test 37.514 (gồm test_pre 31.142 cũ + test_post 6.372 mới, cột `late`) / ext_test 45.422 dương (ext_novel 25.422 chưa có trong IEDB người + ext_known 20.000 đã có, từ 10 dự án PRIDE sau 2024); val và test ~1:20, N2 thực tế ~1:13; 7.034.994 hàng, 207.690 dương). Tập test chính là `test` (giao thức v3 lưu trữ). Dataset v3 (`scripts/data_pipeline/s3_select_af.py`, `s4_build_af.py`,
   `VERSION=_v3`, cột `allele`="ANY") gộp cả bản ghi "HLA class I" chưa gán allele; flank 5 aa có cho cả dương và decoy. Mô hình: chỉ chế độ `!free`; thí nghiệm E, L, allele_holdout không còn ý nghĩa.
   Thí nghiệm K (`scripts/baselines.py`, `src/hla/baselines.py`): so main với công cụ đã công bố trên cùng hàng test. Kế hoạch tổng: `docs/journal_plan.md`.
2. `scripts/prepare_data.py --datasets hla9mer_s2`: raw → `data/processed/hla9mer_s2/` (`dataset.parquet`, fasta, panel, `splits/default.json`).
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

- `9mers/`: bản 9-mer (v1) đã lưu: bản thảo, slide, hình, và bản chụp mã v1 (`9mers/code`, commit 3c9ceaa). Không sửa; phần đang làm (v2, K, mô hình mới) ở gốc repo. Xem `9mers/README.md`.
- `src/`: utils.py (đường dẫn project, log, seed, checkpoint, git hash, `load_secret`, metric nhị phân: AUROC/AUPR/F1)
  - `src/hla/`: lớp thí nghiệm Stage 1: settings.py (Config, mọi tham số), data.py (đọc parquet, pool, pseudosequence), features.py, plm.py
    (ESM-2 150M/650M, ESM C 300M/600M, ProtBert, ProtT5), nets.py (CNN, mCNN, BiLSTM, ConvNeXt, ConvNeXt V2, GAT, GATv2, HGAT, HGATv2, MLP), models.py (cú pháp tên mô hình
    `<kind>[:opt][!free|!reliant][#plm][@neg]`; mạng thuần nhận thêm `#aac`/`#blosum` = đầu vào theo vị trí không PLM), experiments.py (A B C D E F G H T), loao.py (L), metrics.py, results.py, summary.py, runner.py
- `scripts/`: prepare_data.py, copy_data.sh (data/processed → /content/data), plot.py (metrics.csv dạng đường cong → figures/; metrics.csv
  của Stage 1 là bảng kết quả theo thí nghiệm nên plot.py bỏ qua), train.py (`--smoke_test`, `--plan`, `--run A B C E L`, `--set key=value`),
  data_pipeline/ (pipeline thu thập đóng băng, không dùng khi train)
- Thiết kế hiện tại: main = GATv2 (`main: gatv2`); A và B so sánh đầu vào (PLM chính `plm: esmc600m`), còn C đến L, T dùng main trên one-hot (`main_input: onehot`; đặt `plm` để dùng PLM chính,
  nhanh hơn nhiều khi không cần cache PLM). A = bảng 2x2 (aac | PLM) x (LR | main);
  B = encoder khác nhau với cùng classifier main; C = mọi classifier trên đầu vào của main; D = ma trận decoy (cần run riêng với `cache_negs=[N1,N2,N3]`);
  E, L = free / id / reliant trên main (GATv2 có chế độ `!id`); F = tập temporal; G = anchor (đột biến, embed lại PLM); H = rò rỉ theo nghiên cứu;
  T = quét siêu tham số của main từng tham số một (`tune_grid`; chọn theo AUPRC validation, bảng `tables/tune_<main>.csv`).
  Siêu tham số riêng của một mô hình viết trong tên sau `~`: `plm:gatv2!reliant#esmc600m~layers=2,dmodel=128`.
- **Mạng độ dài biến thiên 8-11 (giai đoạn 1, 16/12/2026)**: `src/hla/gine.py` (`gine` = GINE có đặc trưng cạnh, `vgat` = GATv2 trên cùng đồ thị, tuỳ chọn `~flank=1` thêm 5 aa flank mỗi đầu làm nút nối bằng cạnh, `~edge=0` bỏ đặc trưng cạnh),
  đầu vào 22 cột (`data.encode_var`), chỉ `!free`, `lengths: [8,9,10,11]` tự bật `var_input` và chỉ chạy C, F, R, T (bản v3 lưu trữ, huấn luyện `@r5` = 1:5 trộn N1+N2+N3, báo N1, N2, N3 và `ext_novel` riêng).
  Mạng cũ (cnn, gat...) không đổi và vẫn chỉ nhận 9-mer. Smoke test: `python scripts/train.py --smoke_test_var` (data giả `data_sample/make_sample_af.py`). Chưa có ESM-C cho nhánh này (giai đoạn 2: embedding theo chuỗi protein rồi cắt).
- Kết quả: `results/<run>/{train.log, metrics.csv, summary.csv, gap_reliant_vs_free.csv, loao_*.csv, anchor_seed*.csv, attn_map_seed*.csv}`
- `configs/*.yaml`, `data_sample/` (data giả, cùng cấu trúc data thật: `make_sample.py` → `raw/sample/`, `prepare_data.py` → `processed/sample/`; đã commit)
- Mọi đường dẫn tương đối được tính từ thư mục project (`src.utils.project_path`).

## Quy tắc

1. Code chạy trên Colab qua `notebooks/data.ipynb` / `notebooks/train.ipynb`, do người dùng bấm chạy. Claude không chạy được GPU: khi cần chạy thì nói rõ **notebook nào, cell nào, tham số gì** (ví dụ: train.ipynb cell 4, `DATASET='...'`, `EXTRA='--max_steps 2000'`).
2. Trước khi nhờ người dùng chạy: test ở local bằng
   `~/.venvs/HLA-I_presentation/bin/python scripts/train.py --smoke_test`
   (venv nằm ngoài Drive; Mac Intel nên dùng torch 2.2.2 CPU + numpy<2, chỉ ở local; bộ đã kiểm: numpy==1.26.4, pyarrow==17.0.0,
   scikit-learn==1.5.2, scipy==1.13.1, pandas 3.0.6. Cài `scikit-learn`/`pyarrow` không ghim sẽ kéo numpy 2 và làm hỏng torch.)
   Smoke test chạy lại từ đầu (xoá `results/smoke_test/`), dùng embedding giả ghi ở `results/smoke_test/emb_cache`, và **thất bại**
   (exit 1) nếu bất kỳ mô hình nào bị bỏ vì lỗi. Chạy thật cũng in danh sách việc bị bỏ ở cuối `train.log`.
   Đổi định dạng data thì sửa `data_sample/make_sample.py`, chạy nó rồi chạy lại lệnh prepare trong `data_sample/README.md`.
3. Logic đặt trong `.py`, không đặt trong notebook. Notebook chỉ gọi script.
4. Không đọc, không liệt kê sâu thư mục `data/`: Drive đang stream, đọc sẽ kéo data về máy. Chỉ dùng `data_sample/`.
5. Để biết kết quả: `tail` file `results/<run>/train.log`, đọc `results/<run>/metrics.csv`, xem hình trong `figures/`. Không đọc checkpoint.
6. Commit/push chỉ ở máy local; trên Colab chỉ có cell 1b chỉ đọc (fetch + reset). Commit sau mỗi thay đổi có ý nghĩa. Không commit data/, results/, figures/, .secrets/ (đã có trong .gitignore). Hỏi trước khi push.
   Notebook có output do người dùng chạy: trước khi commit, xoá output (`outputs=[]`, `execution_count=None`) để không đưa log vào git; đọc output trước khi xoá nếu cần.
7. GPU (Colab Pro, tính bằng compute units): **T4** để debug, **L4** để train thường, **A100** chỉ khi người dùng đồng ý. Xong việc thì nhắc người dùng chạy **Colab: Remove Server**.
8. Khóa API đọc từ `.secrets/` qua `src.utils.load_secret(NAME)` (file `.secrets/NAME` hoặc dòng `NAME=...` trong `.secrets/.env`). Colab Secrets không chạy trong VS Code. Không in ra, không commit khóa API.
