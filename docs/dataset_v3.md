# Tài liệu Dataset `hla_af_v3` (Allele-Free HLA-I Presentation, 8–11-mer)

> Tài liệu lưu trữ dùng quy ước N1/N2 và tập đánh giá của v3. Giao thức hiện tại nằm ở [HLA-AF811](af811.md).

Tài liệu này mô tả đầy đủ nguồn dữ liệu, quy trình lọc, tách tập chống rò rỉ, sinh decoy, trích xuất ngữ cảnh protein và kiểm tra chất lượng của bộ dữ liệu **`hla_af_v3`** dùng cho bài toán dự đoán trình diện HLA lớp I **không cần allele (allele-free)**. Mọi số liệu dưới đây được đối chiếu trực tiếp từ mã nguồn pipeline (`scripts/data_pipeline/s3_select_af.py`, `s4_build_af.py`, `s1d_pride_tables.py`, `config.py`), thống kê `results/data_inventory/hla_af_v3_stats.json` và log dựng tập `results/af_var_ctx_c1/train.log`.

---

## 1. Phát biểu bài toán & Phạm vi dữ liệu

- **Bài toán**: Phân loại nhị phân mức peptide — cho một peptide tuyến tính độ dài $L \in \{8, 9, 10, 11\}$ (tuỳ chọn kèm ngữ cảnh protein nguồn hoặc 5 aa flank hai đầu N/C), dự đoán peptide đó có được trình diện tự nhiên bởi phức hợp HLA lớp I ở người hay không, **không truyền thông tin allele HLA** (`allele = "ANY"`).
- **Lý do chuyển sang allele-free**: Trên dữ liệu khối phổ (immunopeptidomics) thực tế, một tỷ lệ rất lớn bản ghi trong IEDB chỉ được chú thích ở mức `"HLA class I"` hoặc serotype (chưa phân giải allele 4 chữ số). Trên tập IEDB người tier $\le 1$ (8–11-mer), có **732.271** peptide dương duy nhất, trong đó **397.431** (54,3%) chỉ có nhãn `"HLA class I"` / serotype. Thiết lập allele-free tận dụng toàn bộ các bản ghi khối phổ đa allele này và tránh vòng tròn lệ thuộc vào công cụ gán nhãn allele (deconvolution).

---

## 2. Nguồn dữ liệu & Quy trình lọc dương tính

### 2.1 Nguồn nội bộ (IEDB + UniProt)
1. **IEDB MHC ligand export** (tải ngày 07/12/2026, `s1_collect.py`):
   - Bản xuất gốc: **6.460.483** bản ghi.
   - Lọc tuyến tính (`6.459.712`), MHC lớp I (`4.452.603`), độ dài **8–11 aa** (`3.716.415`), chỉ gồm **20 acid amin chuẩn** (`3.716.380`), chỉ giữ thí nghiệm **khối phổ** (`3.494.534`, loại hoàn toàn dữ liệu ái lực gắn *in vitro* / tier 3).
   - Ở nhánh v3 (`s3_select_af.py`), chỉ giữ bản ghi người (`allele` bắt đầu bằng `HLA`) có kết quả dương tính ở mức **tier $\le 1$** (`cellular.*mass spec`, ligand rửa trực tiếp từ tế bào sống) và gộp về **một dòng duy nhất cho mỗi peptide** (lấy `first_date` sớm nhất, hợp toàn bộ PMID, gắn cờ `resolved` nếu có ít nhất một bản ghi allele 4 chữ số).
2. **Ánh xạ proteome tham chiếu người** (UniProt Swiss-Prot `UP000005640`, `reviewed:true`, `s2_proteins.py`):
   - Khớp chuỗi con chính xác (exact substring match) để gán protein nguồn và trích xuất **5 aa flank đầu N (`n_flank`) và 5 aa flank đầu C (`c_flank`)**.
   - Loại các peptide không khớp proteome người và các peptide **"lang thang" (promiscuous)** khớp hơn **5 protein** (`MAX_PROTEINS_PER_PEPTIDE = 5`), tránh hiện tượng dây chuyền gộp cụm protein khổng lồ và đảm bảo mỗi peptide gắn rõ ràng vào một tập chia.
   - Kết quả khớp proteome: **576.822 / 732.271** peptide dương (~79%), phân bố trên **18.516** protein.
3. **Lọc mốc thời gian** (`T = 2023-12-31`, `E = ngày tải − 6 tháng`):
   - Chỉ giữ bản ghi có ngày công bố `first_date <= E` (tránh hiệu ứng trễ nhập liệu vào IEDB).
   - Trong tập `train` và `val` (`dev`), **chỉ giữ** các peptide có `first_date <= T`.
   - Trong tập `test`, giữ cả peptide cũ (`test_pre`, `late = False`) và peptide mới công bố sau `T` (`test_post`, `late = True`) để đánh giá riêng độ lệch theo thời gian.

### 2.2 Nguồn độc lập ngoài IEDB (`ext_test`, PRIDE sau 2024)
- **Mục đích**: Các công cụ công bố trước đây (MHCflurry 2.0, NetMHCpan, TransHLA) đều huấn luyện trên IEDB, nên cần một tập kiểm tra độc lập hoàn toàn từ dữ liệu immunopeptidomics mới công bố sau 2024.
- **Thu thập & tiền xử lý** (`s1d_pride_tables.py`):
  - Khảo sát 98 dự án immunopeptidomics trên PRIDE từ 01/01/2024; chọn đợt 1 gồm 12 dự án có bảng định danh (`tsv/csv/xlsx`), giữ **10 dự án** đọc sạch (loại `PXD068731` và `PXD068567` do ít 9-mer và nhiễu; `PXD059093` chỉ có bảng protein).
  - Các dự án đọc bằng bộ đọc chuẩn hoá theo phần mềm gốc (**PEAKS** và **FragPipe**): chỉ giữ 20 acid amin chuẩn; loại protein giả (`rev_`, `contam`, `CONT_`); loại PSM có biến đổi hậu dịch mã ngoài oxy hoá Met (`+15.9949`) và carbamidomethyl Cys (`+57.0215`); với bảng PSM của FragPipe lọc thêm `Probability >= 0.99`.
  - Nguồn chính của phần mới (`ext_novel`) đến từ ~9 phòng thí nghiệm (`PXD073207`, `PXD051538`, `PXD061731`, `PXD066255`, `PXD078553`, `PXD062985`, `PXD065279`, `PXD070607`, `PXD070941`...), bao phủ nhiều loại mẫu: dòng tế bào, u hắc tố, mô lành/u, huyết tương (HLA hoà tan), xenograft.
- **Phân tách `ext_novel` và `ext_known`**:
  - Phát hiện thực tế: **79%–100%** peptide của nhiều dự án PRIDE 2025–2026 đã kịp được nhập vào IEDB bản 12/2026.
  - Vì vậy `ext_test` loại bỏ mọi peptide nằm trên protein thuộc `train`/`val` hoặc đã xuất hiện trong `dev`/`test` chính, rồi tách thành hai tập con qua cờ `ext_known`:
    - **`ext_novel`** (`ext_known = False`, **25.422 dương**): peptide **hoàn toàn chưa có trong IEDB người** — đây là tập đánh giá chính khi so với công cụ ngoài.
    - **`ext_known`** (`ext_known = True`, lấy mẫu ngẫu nhiên trần **20.000 dương**): peptide đã từng xuất hiện trong IEDB người (nhưng không thuộc `dev`/`test` của v3), dùng làm tập đối chiếu phụ.

---

## 3. Chia tập chống rò rỉ theo cụm protein

Để tránh rò rỉ thông tin giữa tập huấn luyện và tập kiểm tra qua protein đồng nguồn, đồng dạng (isoform) hoặc họ protein tương đồng (paralog):

1. **Gom cụm hai bước** (`s2_proteins.py`):
   - Hợp nhất (union-find) mọi cặp protein chia sẻ chung ít nhất một peptide dương.
   - Gom cụm bằng **MMseqs2** ở ngưỡng **30% độ tương đồng chuỗi** (`CLUSTER_IDENTITY = 0.3`) và **50% độ phủ** (`CLUSTER_COVERAGE = 0.5`).
2. **Lọc pool protein** (`s3_select_af.py`):
   - Chỉ giữ protein có ít nhất **10 ligand dương** (`MIN_LIGANDS_PER_PROTEIN = 10`).
   - Loại bỏ các cụm quá lớn (nhiều hơn `MAX_GROUP_FRAC = 25%` kích thước tập nhỏ nhất, tức >100 protein/cụm) để một họ protein không chi phối cả một tập.
3. **Phân bổ tập theo cụm** (`SEED = 20260101`, băm xác định theo `group_id`):
   - Mục tiêu số protein nguồn: **`train` = 3.000 protein** (`split = dev, fold = 1`), **`val` = 400 protein** (`split = dev, fold = 0`), **`test` = 800 protein** (`split = test, fold = -1`).
   - Toàn bộ một cụm protein nằm trọn trong đúng một tập → **0% rò rỉ cụm protein** và **0% rò rỉ chuỗi peptide** giữa `dev`, `test` và `ext_test`.

---

## 4. Thiết kế 3 loại Decoy & Flank 5 aa

Vì khối phổ chỉ quan sát được peptide trình diện (không chứng minh được âm tính thật), mỗi peptide dương được ghép với **3 loại decoy có cùng độ dài $L$**, nhằm bóc tách từng nguồn tín hiệu khác nhau:

| Loại decoy | Định nghĩa | Tín hiệu bị chặn (shortcut blocked) | Flank 5 aa N/C | Vị trí tự nhiên trong protein (`#ctx`) |
|---|---|---|---|---|
| **N1** | Đoạn ngẫu nhiên độ dài $L$ lấy từ pool protein cùng tập (val/test mở rộng thêm các protein ngoài pool, chia đôi theo băm để val và test không trùng nhau, không bao giờ lấy từ protein `train`) | Chặn mô hình chỉ học "chuỗi giống peptide tự nhiên" | Lấy từ cửa sổ protein thật của chính decoy | Có |
| **N2** | Đoạn ngẫu nhiên độ dài $L$ lấy từ **chính protein nguồn** của peptide dương | Chặn tín hiệu mức protein (biểu hiện gen, vị trí dưới tế bào, thành phần acid amin đặc trưng của protein) | Lấy từ cửa sổ protein thật của chính decoy | Có |
| **N3** | Xáo trộn ngẫu nhiên các residue của chính peptide dương | Giữ nguyên thành phần acid amin (AAC); chỉ còn **thứ tự vị trí / motif neo** phân biệt hai lớp | Giữ flank của peptide dương gốc | Không (bị bỏ khi bật `#ctx`) |

- **Khử nhiễm dương tính & lồng nhau (`NESTED_FILTER = True`)**: Mọi ứng viên decoy đều bị loại nếu trùng với bất kỳ peptide dương nào đã từng quan sát (mọi allele trong IEDB và cả `ext_test`), hoặc là **chuỗi con / chuỗi mẹ lồng nhau** của một ligand đã biết.
- **Chống rò rỉ flank**: Cả peptide dương lẫn decoy N1/N2 đều được trích xuất flank 5 aa theo cùng quy tắc từ chuỗi UniProt, đảm bảo mô hình không thể gian lận dựa vào việc có hay thiếu flank (độ lệch tỉ lệ đủ flank 2 đầu giữa dương và decoy được kiểm tra phải `< 3%`).
- **Tỉ lệ dương : âm**:
  - `train`: mục tiêu **1:5** mỗi loại decoy (`NEG_RATIO_TRAIN = 5`), thực tế sau khử trùng và protein dày ligand là ~1:4.70 (N1) và ~1:4.45 (N2).
  - `val`, `test`, `ext_test`: mục tiêu **1:20** mỗi loại decoy (`NEG_RATIO_EVAL = 20`, khớp chuẩn BigMHC / NetMHCpan-4.x; chance AUPRC $\approx 0.048$–$0.053$). Riêng `test|N2` đạt thực tế **1:13.0** (chance `0.071`) do một số protein giàu ligand cạn cửa sổ không lồng nhau.

---

## 5. Bảng thống kê quy mô `hla_af_v3`

### 5.1 Tổng quan theo tập chia & loại decoy
Tổng dataset: **7.034.994 hàng**, **207.690 dương**, **262 nghiên cứu** (nguồn: `results/data_inventory/hla_af_v3_stats.json`, `results/af_var_ctx_c1/metrics.csv`).

| Tập chia (`split` / tập con) | Dương (`pos`) | Decoy N1 (chance) | Decoy N2 (chance) | Decoy N3 | Ghi chú |
|---|---:|---:|---:|---:|---|
| **`dev`** (gồm `train` + `val`) | **124.754** | 804.979 | 699.932 | 856.220 | 3.000 protein train + 400 protein val (`first_date <= 2023-12-31`) |
| ↳ `dev/train` (`fold = 1`) | 109.253 | 513.946 (tỉ lệ 1:4.70) | 486.212 (tỉ lệ 1:4.45) | — | Tập huấn luyện chính (`@r5N1`, `@r5N2`) |
| ↳ `dev/val` (`fold = 0`) | 15.501 | ~291.033 (~1:18.8) | ~213.720 (~1:13.8) | — | Chọn epoch tốt nhất & ngưỡng quyết định |
| **`test`** (protein chưa thấy) | **37.514** | 719.468 (`0.050`) | 488.347 (`0.071`) | 750.148 | 800 protein; gồm `test_pre` (31.142) + `test_post` (6.372, sau 2023) |
| **`ext_test`** (10 dự án PRIDE >2024) | **45.422** | 809.253 | 792.015 | 906.942 | Nguồn ngoài IEDB |
| ↳ **`ext_novel`** (chưa có trong IEDB) | **25.422** | 464.711 (`0.052`) | 451.894 (`0.053`) | — | **Tập đánh giá chính khi so với công cụ ngoài** |
| ↳ `ext_known` (đã có trong IEDB) | 20.000 | 344.542 | 340.121 | — | Tập đối chiếu phụ (trần 20.000 dương) |
| **Tổng cộng** | **207.690** | **2.333.700** | **1.980.294** | **2.513.310** | **7.034.994 hàng** |

*(Khi bật ngữ cảnh chuỗi protein `#ctx` bằng `scripts/build_ctx.py`: toàn bộ **207.690 dương**, toàn bộ N1 và N2 đều khớp vị trí tự nhiên trên **20.358 protein** / **11.403.571 residue**, giữ chính xác **4.521.684 hàng** và chỉ loại N3.)*

### 5.2 Phân bố peptide dương theo độ dài (8–11 aa)

| Độ dài | `dev` | `test` | `ext_test` | Tổng dương | Tỉ trọng (%) |
|---|---:|---:|---:|---:|---:|
| **8-mer** | 16.865 | 5.837 | 8.233 | **30.935** | 14,9% |
| **9-mer** | 67.411 | 19.944 | 22.325 | **109.680** | 52,8% |
| **10-mer** | 24.613 | 7.052 | 8.696 | **40.361** | 19,4% |
| **11-mer** | 15.865 | 4.681 | 6.168 | **26.714** | 12,9% |
| **Tổng** | **124.754** | **37.514** | **45.422** | **207.690** | **100,0%** |

---

## 6. Kiểm định chất lượng tự động (0 lỗi)

Script `s4_build_af.py` tự động chạy 12 kiểm tra toàn vẹn và ghi vào `validation_report.txt` (bản v3 đạt **0 lỗi**):
1. Đủ các cột bắt buộc (`peptide`, `allele`, `label`, `neg_type`, `split`, `fold`, `n_flank`, `c_flank`).
2. Mọi peptide chỉ gồm 20 acid amin chuẩn và có độ dài thuộc `{8, 9, 10, 11}`.
3. Mọi decoy có cùng độ dài với peptide dương đối chiếu (`parent`).
4. Nhất quán nhãn (`neg_type == "pos"` $\iff$ `label == 1`).
5. Mỗi chuỗi peptide chỉ xuất hiện ở đúng một `protein_split`.
6. **0 chuỗi peptide** trùng lặp giữa `dev` và `test` / `ext_test`.
7. Decoy N1, N2, N3 không trùng với bất kỳ peptide dương nào trong toàn bộ IEDB và `ext_test`.
8. Decoy (mẫu kiểm tra 5.000 hàng) không lồng nhau (substring/superstring) với bất kỳ ligand nào đã biết.
9. Tỉ lệ có đủ flank 5 aa hai đầu giữa lớp dương và lớp decoy lệch `< 3` điểm %.
10. Toàn bộ dương trong `ext_novel` (`ext_known = False`) không xuất hiện trong tập dương IEDB người.
11. Không có peptide nào của `ext_test` xuất hiện trong `dev`.

---

## 7. Hạn chế cần nêu rõ trong bài báo

1. **Decoy không phải âm tính thực nghiệm**: Giống mọi bộ dữ liệu khối phổ HLA-I, một phần nhỏ decoy N1/N2 có thể thực chất được trình diện nhưng chưa được phát hiện do giới hạn độ nhạy của MS hoặc không khớp kiểu gen HLA của mẫu thí nghiệm.
2. **Độ chênh tỉ lệ N2 ở tập đánh giá**: Do protein giàu ligand cạn cửa sổ không lồng nhau, `test|N2` có tỉ lệ thực tế ~1:13 (chance `0.071`) thay vì 1:20 (chance `0.050` ở `test|N1`); vì vậy AUPRC của N1 và N2 phải luôn báo kèm `chance_auprc` và không so sánh ngang trực tiếp mà không quy đổi tỉ lệ.
3. **Chất lượng định danh của `ext_test`**: Các bảng peptide PRIDE giữ ngưỡng FDR gốc của tác giả (PEAKS / FragPipe, thường 1% FDR), không chạy lại bộ tìm kiếm phổ thô, và có chứa một số mẫu có can thiệp sinh học (thuốc, xenograft).
4. **Không gán allele**: `hla_af_v3` đánh giá khả năng trình diện chung trên quần thể HLA-I người (allele-free); kết quả không thay thế bài toán dự đoán gắn đặc hiệu cho một allele cụ thể của từng bệnh nhân.
