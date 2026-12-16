# Kế hoạch mở rộng scope để gửi journal

Cập nhật: 15/12/2026. Nền: `manuscript/main.tex` (bản nháp đầy đủ, 37 allele, 9-mer, thí nghiệm A–H, L, T).

## 1. Luận điểm hiện tại và rủi ro khi phản biện

Luận điểm: với 9-mer, PLM đóng băng không hơn one-hot; thiết kế đánh giá (decoy, split, allele) làm điểm số dao động nhiều hơn lựa chọn biểu diễn.

Đây là kết quả âm tính kèm benchmark. Phản biện dễ gặp, theo mức nguy hiểm:

| # | Phản biện | Hiện trạng |
|---|---|---|
| 1 | Không so với NetMHCpan-4.1/4.2, MHCflurry 2.0, MixMHCpred trên cùng test | Chưa làm (tự nêu trong Limitations) |
| 2 | "PLM đóng băng, peptide trần 9-mer" là thiết lập bất lợi cho PLM; chưa thử ngữ cảnh protein nguồn hay fine-tune | Chưa làm; Discussion nêu giả thuyết "ngoài phân phối" nhưng chưa kiểm chứng |
| 3 | Chỉ 9-mer, 37 allele; công cụ thực tế xử lý 8–11-mer | Pipeline đã giữ 8–11 ở bước lọc, chưa dùng |
| 4 | Không có kiểm định thống kê (chỉ độ lệch chuẩn 3 seed); chênh 0.004 vs seed spread | Chưa có CI bootstrap, chưa test ghép cặp |
| 5 | Tập test nhỏ (unseen allele 3 allele, B*27:05 chiếm 292/577; temporal 245 dương) | Đã nêu, chưa khắc phục |
| 6 | Không có dữ liệu ngoài độc lập (ngoài IEDB) | Chưa có |
| 7 | Mã và dữ liệu "theo yêu cầu" | Hầu hết journal đòi công khai |
| 8 | Nhiều bài 2024–2026 báo PLM có lợi (TransHLA/ESM2, PHLA-SiNet/ESM-Pep, BeitAI-pHLA, SiaScoreNet, HLABERT) | Chưa trích và chưa giải thích vì sao kết luận khác |

Về tính mới: các bài PLM ở dòng 8 so sánh khác thiết lập (negative, split, allele khác nhau), nên một so sánh có kiểm soát là khoảng trống thật. Đây là điểm bán chính, nhưng chỉ đứng vững khi dòng 1, 2, 4 được xử lý. (Danh sách bài lấy từ PubMed/web ngày 15/12; cần đọc toàn văn trước khi trích số liệu.)

## 2. Hướng bài báo (cần chốt)

- **H1 (khuyến nghị): benchmark có kiểm soát + kết quả âm tính về PLM.** Giữ khung hiện tại, bổ sung phần 3 (P0 + P1). Phù hợp tạp chí tin sinh học/miễn dịch tin học tầm trung đến khá. Khả thi nhất.
- **H2: mô hình mới vượt công cụ đã công bố.** Cần thắng NetMHCpan/MHCflurry trên dữ liệu chung; dữ liệu hiện tại (9-mer, 37 allele) khó đủ; rủi ro cao.
- **H3: resource/dataset paper** (dataset + giao thức split/decoy). Nhẹ hơn nhưng ít trích dẫn hơn; có thể gộp làm một phần của H1.

Tạp chí (theo hiểu biết hiện có, cần kiểm lại phạm vi, phí, chính sách từng nơi trước khi chọn): nhóm vừa sức cho H1 gồm Bioinformatics Advances, BMC Bioinformatics, Computational and Structural Biotechnology Journal, Frontiers in Immunology, GigaScience; nhóm mục tiêu cao hơn gồm Briefings in Bioinformatics, PLOS Computational Biology, Bioinformatics. Chọn sau khi có kết quả P1.

## 3. Công việc, theo giai đoạn

### P0 — Sửa nền (rẻ, bắt buộc)
1. Công khai mã (repo public) và dữ liệu xử lý (Zenodo/DOI); kiểm tra điều khoản IEDB/UniProt khi phân phối lại. Sửa mục Data and code availability.
2. Thống kê: 5 seed thay vì 3; CI bootstrap theo cụm protein (không theo peptide); kiểm định ghép cặp giữa các mô hình trên cùng seed. Chỉ khẳng định chênh lệch khi vượt CI.
3. Quy trình chọn siêu tham số theo validation (CLAUDE.md đã quy định); trong bản thảo T hiện báo trên test, ghi rõ là phân tích độ nhạy.
4. Kiểm tra nhãn allele: dữ liệu IEDB đơn allele (mono-allelic) hay đa allele đã gán? Nếu có gán bằng công cụ, ghi rõ vì có nguy cơ vòng tròn với NetMHCpan.
5. Làm tròn tập test: gộp unseen-allele thành LOAO là chính, bỏ phụ thuộc vào B*27:05.

### P1 — Phần quyết định chấp nhận bài (H1)
6. **Thí nghiệm I — PLM có ngữ cảnh.** Embed peptide kèm ±k residue của protein nguồn (đã có `parent`/fasta), lấy lại 9 vị trí. Kiểm chứng trực tiếp giả thuyết "PLM không thích peptide trần". Cũng cho tín hiệu cắt proteasome.
7. **Thí nghiệm J — fine-tune PLM** (LoRA hoặc mở vài lớp cuối) trên ESM-2 150M và ESM C 300M; một mốc "có fine-tune" là đủ để nói giới hạn.
8. **Thí nghiệm K — baseline đã công bố trên cùng test:** NetMHCpan-4.1/4.2, MHCflurry 2.0, MixMHCpred. Lưu ý: (a) các công cụ này có thể đã huấn luyện trên peptide/protein trong test của ta, nên đối chiếu thiên vị có lợi cho họ, cần ghi rõ và ưu tiên tập temporal mở rộng; (b) NetMHCpan cần giấy phép học thuật DTU, bạn cần tự đăng ký; MHCflurry cài bằng pip.
9. **Mở rộng độ dài 8–11** (tối thiểu 10-mer và 8-mer) hoặc ghi rõ lý do giới hạn 9-mer; tác động tới `data.py`, pseudosequence và pipeline.
10. PLM cho allele (embedding chuỗi HLA) thay cho pseudosequence, để so công bằng với các bài PLM.

### P2 — Làm bài mạnh hơn (nếu còn thời gian)
11. Dữ liệu ngoài: một/hai nghiên cứu immunopeptidomics công bố sau thời điểm xuất dữ liệu, không thuộc IEDB hiện có, làm tập temporal lớn hơn.
12. Hạ lưu: xếp hạng neoepitope/immunogenicity trên một tập công khai nhỏ để cho thấy dùng được.
13. Hiệu chỉnh (calibration) và phân tích lỗi theo allele, theo độ dài, theo loại decoy.

### P3 — Viết và nộp
14. Tổng quan tài liệu thật (PLM cho MHC; benchmark/leakage). Bản nháp mới có 22 tài liệu, chưa có mục Related work.
15. Chuyển bản LaTeX sang mẫu của tạp chí đã chọn; thông tin tác giả/đơn vị (hiện "Anonymous"); cover letter; checklist chính sách dữ liệu/AI của tạp chí.

## 4. Gợi ý thứ tự thực hiện
P0 (1–2 tuần, chủ yếu code local) → K (baseline, nhanh, quyết định bài có đứng được không) → I → J → 9/10 → P2 → viết. Nên làm K sớm: nếu mô hình thua xa NetMHCpan thì đổi cách đóng khung (benchmark, không phải "tốt nhất") trước khi tốn GPU cho J.

## 5. Ảnh hưởng tới dự án
- Mã: thêm thí nghiệm mới vào `src/hla/experiments.py` (mã còn trống: I, J, K, M…), module `flank.py` (ngữ cảnh protein), module `baselines.py` (nhập điểm công cụ ngoài), bootstrap trong `metrics.py`/`summary.py`.
- Chạy trên Colab: I, J cần L4/A100; K chạy CPU. Theo CLAUDE.md, sẽ nói rõ notebook/cell/tham số mỗi lần cần chạy.
- `CLAUDE.md` mục "Bài toán & benchmark" còn TODO: cập nhật khi chốt hướng.

---

## 6. Quyết định ngày 15/12/2026: hướng H2 (mô hình mới), H1 là phương án dự phòng

### 6.1 Phạm vi dữ liệu đã chốt
| Mục | Chọn | Hệ quả |
|---|---|---|
| Độ dài | **8–11** | Dựng lại dataset; N1 (ngẫu nhiên proteome) và N3 (xáo trộn) tạo theo từng độ dài; N2 lấy cùng độ dài từ cùng protein. Mọi thí nghiệm chạy lại. Pipeline `scripts/data_pipeline/` đang "đóng băng": phải mở lại (s3_select, s4_build). |
| Allele | **khoảng 80–100** | Lấy allele có ít nhất N dương (N chốt sau khi đếm trên dữ liệu thật, chưa đếm). LOAO và unseen-allele có nhiều allele hơn. Pseudosequence phải tạo được cho mọi allele. |
| Nguồn | **IEDB (nền) + Sarkizova 2020 đơn allele + tập test độc lập sau 2024** | Sarkizova: hơn 185.000 peptide, 95 dòng đơn allele; kiểm tra trùng với IEDB và giấy phép trước khi dùng. Tập sau 2024: tìm và tải thủ công, dùng làm tập test cuối, không dùng để chọn mô hình. |

Việc phải làm trước khi tin kết quả so sánh: kiểm tra peptide/nghiên cứu trùng giữa tập test và dữ liệu huấn luyện công khai của từng công cụ ngoài (chưa xác nhận được NetMHCpan-4.2 có dùng Sarkizova hay không).

### 6.2 Mô hình đề xuất: ESM-C + GINE / Gated-GIN
Đồ thị có số nút thay đổi: L nút peptide (L = 8..11) + 34 nút rãnh HLA (hoặc một nút allele như hiện nay). GINE: `h_i' = MLP((1+eps) h_i + sum_j ReLU(h_j + W_e e_ij))`. Gated-GIN (định nghĩa dùng ở đây, cần bạn xác nhận hoặc chỉ nguồn nếu ý khác): `z = sigmoid(W_g [h_i ; agg_i])`, `h_i' = z * MLP(...) + (1 - z) * h_i`. Cổng cho phép nút bỏ qua thông điệp; tổng (không phải softmax) giữ được số lượng láng giềng.

Điều kiện nền: ở thí nghiệm B, ESM C 600M đóng băng trên peptide trần cho AUPRC 0.808, thấp hơn one-hot 0.863 (cùng GATv2). Vì vậy "PLM + GINE" không tự động tốt hơn; các thành phần mới dưới đây phải giải thích được vì sao PLM sẽ có ích.

| # | Thành phần mới | Lý do | Ablation |
|---|---|---|---|
| N1 | Hợp nhất có cổng giữa PLM và embedding acid amin học được (one-hot) ở đầu vào | Mô hình có thể quay về one-hot khi PLM không giúp | PLM-only, one-hot-only, cổng |
| N2 | Ngữ cảnh protein nguồn: embed peptide kèm ±k residue, lấy lại các vị trí | PLM quen với chuỗi dài; thêm tín hiệu xử lý proteasome | k = 0, 5, 15 |
| N3 | PLM cho phía HLA: embed toàn chuỗi HLA, lấy 34 vị trí rãnh | Cùng lý do ở trên, và so công bằng với các bài PLM | pseudosequence vs embedding |
| N4 | Mã vị trí kép: chỉ số từ đầu N và từ đầu C | Anchor PΩ dịch theo độ dài 8–11 | bỏ từng mã |
| N5 (tuỳ chọn) | Đặc trưng cạnh peptide–rãnh từ túi B/F (cấu trúc), nút ở hai đầu peptide nối với túi tương ứng | Dùng đúng điểm mạnh của GINE (đặc trưng cạnh) | có/không đặc trưng cạnh |

### 6.3 Đóng góp dự kiến (xếp theo độ chắc chắn)
1. Giao thức đánh giá (split theo cụm protein, 3 loại decoy, temporal, study-holdout, LOAO, tập ngoài sau 2024): đã có, mở rộng sang 8–11 và 80–100 allele. Đứng được dù mô hình mới không thắng.
2. Bằng chứng có kiểm soát về khi nào PLM có ích: đóng băng, có ngữ cảnh, fine-tune, có cổng (mở rộng kết quả A/B hiện tại).
3. Mô hình đồ thị nhận độ dài 8–11 với allele chưa thấy, so với GATv2 và công cụ đã công bố (chỉ nêu "tốt hơn" nếu CI không chạm nhau trên tập ngoài).

### 6.4 Thứ tự thực hiện
- **Bước 0 (không cần dựng lại dữ liệu):** thêm `gine` và `gatedgin` vào `nets.py`, chạy thí nghiệm C trên dataset 9-mer hiện có, so với GATv2 (0.865). Nếu không tốt hơn, bỏ hoặc đổi thiết kế sớm.
- **Bước 1:** chạy K trên dataset hiện có để biết vị thế so với MHCflurry (rẻ).
- **Bước 2:** dựng dataset v2 (8–11, 80–100 allele, + Sarkizova, + tập sau 2024). Dùng `run_name` mới, không trộn với kết quả cũ.
- **Bước 3:** N1–N4 (rồi N5), ablation từng cái.
- **Bước 4:** K, LOAO, tập ngoài; viết bài (dự phòng: đóng khung H1 nếu mô hình không thắng).

### 6.5 Trạng thái dựng dataset v2 (16/12/2026)
- Code pipeline đã sửa và chạy thử bằng dữ liệu tổng hợp (s1b, s2, s3, s3d, s4: 0 lỗi kiểm tra): `scripts/data_pipeline/` (xem README ở đó), data.ipynb mục 1c.
- **Chưa chạy trên dữ liệu thật.** Ba việc cần bạn: (1) tải bảng peptide Sarkizova 2020 và các nghiên cứu sau 2024 vào `datasets/raw/external/` (tôi không tải; kiểm tra giấy phép và định dạng cột), (2) chạy cell A của mục 1c rồi đọc báo cáo s1b: nếu hầu hết cặp Sarkizova đã là dương trong IEDB thì nguồn đó không thêm gì mới, (3) chạy cell B, đọc bảng `[6.0]`, chốt ngưỡng allele để có 80-100 allele.
- Giới hạn đã biết: ngưỡng `MIN_POS_PER_ALLELE=200`, `MIN_STUDIES=3`, `MAX_TOP_STUDY_SHARE=0.9` là đoán, chưa dựa trên số đếm thật. Số protein mỗi tập (600/200/200) giữ như v1; với 4 độ dài và nhiều allele hơn, dataset sẽ lớn hơn v1 vài lần (NEG_RATIO=20), có thể cần giảm NEG_RATIO hoặc cache.
- Mô hình hiện tại (nets, PLM, features) cố định 9 vị trí nên chỉ chạy trên phần 9-mer của v2; mô hình độ dài biến thiên (GINE/Gated-GIN) là bước sau.

### 6.6 Nguồn ngoài: kết quả kiểm tra (16/12/2026)
- **Sarkizova 2020 gần như đã nằm trong IEDB.** s1b trên IEDB thật: 160.347/173.026 cặp (92,7%) đã là dương; IEDB có 193.925 cặp dương mang PMID 31844290. Thêm vào chỉ được 12.679 cặp mới, và không thêm allele đáng kể (IEDB 4 chữ số chỉ có 126 allele, tối đa 96 allele nếu hạ ngưỡng xuống `n_pos>=50`, chấp nhận 1 nghiên cứu). Vì vậy Sarkizova **không** là tập kiểm tra độc lập và không đáng dựng lại dataset. File: `datasets/raw/external/sarkizova2020_mono.csv` (sheet `e` của Sup_Tab1, 186.465 dòng); kết quả s1b ở `datasets/interim_v2b` (thư mục thử, có thể xoá).
- **`ext_test` phải đến từ dữ liệu sau 2024 chưa vào IEDB.** Tra PRIDE (từ khoá immunopeptidome, từ 2024-01-01): 98 dự án, 21 dự án khớp từ khoá allele đã biết. Ứng viên theo tiêu đề (CHƯA đọc nội dung): PXD070374, PXD073207, PXD061101, PXD058267, PXD063219, PXD051538. Loại: PXD065200 và PXD057177 (peptide gắn benzylpenicillin).
- Quy trình thu thập: xem câu trả lời cuối cuộc trò chuyện ngày 16/12; tóm tắt: chọn dự án, lấy bảng peptide, chuẩn hoá thành CSV (peptide, allele), s1b với `role="ext_test"` (tự bỏ cặp đã có trong IEDB), s2 đến s4 dựng lại.

### 6.7 Chuyển sang ALLELE-FREE (16/12/2026)
- Quyết định: bài toán = peptide có được HLA-I người trình diện không, **không nhận allele** (nhãn dương: peptide từ HLA-I người, gồm cả bản ghi "HLA class I" chưa gán allele). Không làm cả allele-aware lẫn allele-free.
- Tra tài liệu (PubMed, 16/12/2026, không đầy đủ; chi tiết ở `docs/related_work.md`): **có một công cụ allele-free đã công bố: TransHLA** (GigaScience 2025; chỉ peptide, ESM2, không flank, âm cùng protein 1:1, mã MIT), nên không được viết "chưa ai làm". Gần nhất còn có MHCrank (Cell Rep Methods 2022, xử lý peptide độc lập allele, cần flank; decoy chỉ giữ ái lực cao), phần AP của MHCflurry 2.0, và Zanzotto 2026 (npj Syst Biol Appl: bỏ allele hầu như không giảm điểm, coi là artifact của dữ liệu). Điểm mới của ta nằm ở thiết kế đánh giá và dữ liệu (flank, ligand khối phổ, tách theo cụm protein và thời gian, tập ngoài PRIDE, ba loại decoy), phải so trực tiếp với TransHLA (cả bản công bố và bản huấn luyện lại trên `train` của v3).
- Số đo trên IEDB thật (tier <= 1, 8-11-mer): 732.271 peptide dương duy nhất; 397.431 chỉ có bản ghi "HLA class I"/serotype; 576.822 (79%) khớp được protein, 18.516 protein; 103.985 peptide có ngày đầu sau 2023-12-31.
- Hệ quả: bỏ panel 82 allele, allele holdout, LOAO, nút allele, PLM cho HLA. Giữ split theo cụm protein, temporal, study-holdout, ext_test (mọi dự án PRIDE, không cần đơn allele).
- Dữ liệu v2e (allele-resolved, có ext_test 27.424 dương từ PXD073207 và PXD051538, 7.961.445 hàng, 0 lỗi) vẫn còn trên Drive (`final_v2e`) như một tập tham khảo mono-allelic sạch.
- Chưa chốt: cách so với công cụ ngoài (max điểm trên nhóm allele; MHCrank / AP của MHCflurry cho phần xử lý). Mô hình: GINE / Gated-GIN với đầu vào peptide (+ PLM, flank tuỳ chọn) bỏ nút allele.

### 6.8 Cách so với công cụ ngoài, hướng allele-free (đề xuất 16/12/2026)
Công cụ ngoài (NetMHCpan, MHCflurry, MixMHCpred) cần allele, mô hình của ta thì không. Giao thức:
1. **Điểm allele-free của công cụ T** cho peptide p: `S_T(p) = max_{a in A} score_T(p, a)` (điểm trình diện EL hoặc presentation score), với `A` là một nhóm allele cố định.
2. **Ba nhóm A, báo cáo cả ba:**
   - `A12`: 12 allele tham chiếu đại diện các siêu nhóm HLA (đề xuất: A*01:01, A*02:01, A*03:01, A*24:02, A*26:01, B*07:02, B*08:01, B*27:05, B*39:01, B*40:01, B*58:01, B*15:01; danh sách cần đối chiếu với tài liệu của nhóm NetMHCpan, chưa kiểm);
   - `A82`: 82 allele của dataset v2 (đủ dữ liệu);
   - đường cong theo kích thước `|A|` (1, 3, 6, 12, 82; xếp theo tần suất): lấy max trên nhiều allele làm tăng dương tính giả, nên không có một `|A|` "đúng", chỉ có độ nhạy.
3. **Tập đánh giá:** `conv_test` (1:20), `temporal`, `ext_test` (độc lập, peptide không có trong IEDB người). `ext_test` là kết quả chính cho so sánh, vì công cụ ngoài có thể đã huấn luyện trên IEDB.
4. **Công cụ, theo thứ tự ưu tiên:** (a) MHCflurry 2.0: miễn phí, `pip`, chạy được trên Colab; lấy cả presentation score (max trên A) và điểm xử lý (không cần allele, dùng flank 5 aa của dataset); (b) NetMHCpan-4.1 hoặc 4.2: cần giấy phép học thuật DTU, bạn tự đăng ký; (c) MixMHCpred, BigMHC: tuỳ chọn; (d) MHCrank cho phần xử lý nếu có mã công khai.
5. **Phân tích phụ (tập đã gán allele):** với dương có allele 4 chữ số (khoảng 40% peptide dương), điểm công cụ ở **đúng allele** làm cận trên "biết allele"; cho thấy mất bao nhiêu khi allele không biết.
6. **Ràng buộc phải nêu trong bài:** công cụ ngoài có lợi thế (nhận allele); thiên lệch theo `|A|`; có thể đã thấy dữ liệu test; chỉ số theo ngưỡng không so được (ngưỡng chọn trên val của ta). Chỉ báo AUPRC, AUROC, rec@P0.9 với bootstrap theo cụm protein.

### 6.9 Gộp conv_test và temporal (16/12/2026)
- v3 chỉ có `test` (protein chưa thấy; 37.514 dương) + cờ `late`; `test_pre` / `test_post` là phần cũ / mới để phân tích độ lệch theo thời gian. Train và val vẫn chỉ giữ dữ liệu trước 2023-12-31. `ext_test` giữ riêng (nguồn ngoài IEDB, so với công cụ ngoài).
- Mã: `Config.primary_split` ("test" cho v3, "conv_test" mặc định cho v1/v2), `configs/af_v3.yaml`.

### 6.10 Tỉ lệ dương:âm của các công trình liên quan (16/12/2026)
Chi tiết ở `docs/related_work.md` mục 8. Tóm tắt: đánh giá ở 1:1 (TransHLA), 1:5 (MUNIS), khoảng 1:20 (NetMHCpan-4.x, BigMHC), 1:99 (MHCflurry 2.0, MHCrank), 1:999 (RBM-MHC); không có chuẩn chung. Test của ta khoảng 1:20 mỗi loại decoy, khớp NetMHCpan / BigMHC. Kế hoạch: báo cáo chính ở 1:20, và đánh giá lại ở 1:1, 1:5, 1:99 bằng trọng số cho âm (hạ chính xác, nâng ước lượng); báo N1 và N2 riêng; báo PPV ở N = số ligand và N = 0,95 lần số ligand.

**Chỉnh 6.10 (16/12/2026):** lưới tỉ lệ đánh giá chính là **1:1, 1:5, 1:10, 1:20** (hạ từ 1:20 bằng trọng số cho âm, chính xác, không ngoại suy; N2 chỉ có khoảng 13 âm mỗi dương nên mức 1:20 của N2 thực tế là khoảng 1:13). 1:99 (MHCflurry, MHCrank, RBM-MHC) chỉ là phần phụ, ước lượng bằng cách nâng trọng số, ghi rõ là ước lượng.

### 6.11 Mở rộng ext_test (16/12/2026)
- Từ 98 dự án PRIDE (2024 trở đi) chọn đợt 1 gồm 12 dự án có bảng tsv/csv/xlsx; 10 đọc được, 2 loại (PXD068731, PXD068567: ít 9-mer, nhiễu), PXD059093 chỉ có bảng protein. Bộ đọc: `scripts/data_pipeline/s1d_pride_tables.py`.
- Phát hiện: 79 đến 100% peptide của các dự án 2025–2026 **đã có trong IEDB người** (IEDB đã nhập các bài này), nên lọc "chưa có trong IEDB" chỉ còn rất ít. Đổi cách: ext_test giữ cả peptide mới (`ext_novel`) và mẫu ngẫu nhiên peptide đã có (`ext_known`, trần 20.000, cờ `ext_known`).
- Kết quả: ext_test 45.422 dương = 25.422 mới + 20.000 đã có, decoy khoảng 1:17 đến 1:20 (chance 0.048 đến 0.056). Báo cáo chính nên là `ext_novel`; `ext_known` chỉ phụ vì công cụ ngoài có thể đã thấy các peptide này. Nguồn của ext_novel gồm 7 dự án mới và PXD073207, PXD051538 (khoảng 9 phòng thí nghiệm); phần lớn là dòng tế bào, u hắc tố, mô và huyết tương.
- Hạn chế: chất lượng định danh do tác giả quyết định (PEAKS, FragPipe; thường 1% FDR, không tự kiểm lại); mẫu có can thiệp (thuốc, xenograft) lẫn trong ext_test; chưa dùng 2 dự án nhiễu, các dự án `.msf`, `.mzid` nặng.

## 6.12 Giai đoạn 1 mô hình đồ thị độ dài biến thiên (16/12/2026)

Quyết định (sau thảo luận): ESM-C đóng băng, nhúng cả chuỗi protein rồi cắt cửa sổ (giai đoạn 2); flank có hai chế độ (không có / nút flank nối bằng cạnh); thử trên 8-11-mer trước.
Giai đoạn 1 (đã code, mới chỉ chạy smoke test trên data giả): `gine` (GINE, cạnh có đặc trưng) và `vgat` (GATv2 cùng đồ thị, không đặc trưng cạnh), mỗi cái có `~flank=1`; thêm `gine~edge=0`. Năm mô hình trong `configs/af_v3_var.yaml`, huấn luyện 1:5 trộn N1+N2+N3, kiểm tra trên `test` và `ext_novel`, N1/N2/N3 riêng.
Câu hỏi cần trả lời bằng kết quả: (1) GINE hơn GATv2 không (và phần hơn đến từ cạnh hay từ cộng tổng: so `gine` với `gine~edge=0` và `vgat`); (2) flank có giúp không; (3) 8-11-mer có làm giảm điểm 9-mer không (so với gatv2 cũ trên 9-mer v3).
Chưa làm: ESM-C. Vấn đề mở của giai đoạn 2: decoy N3 (xáo trộn) không có vị trí tự nhiên trong protein, nên nhánh PLM có thể chỉ huấn luyện và báo N1, N2.

## 6.13 Kết quả đầu tiên của giai đoạn 2 (16/12/2026, 1 seed, T4; `results/af_var_ctx_c1/`)

Thiết lập: dataset v3, 8-11-mer, ESM C 600M đóng băng nhúng cả chuỗi protein (20.358 protein, 11,4 triệu residue), PCA cố định 128 chiều (giữ 75,3% phương sai), cắt cửa sổ, hợp nhất bằng cổng với embedding học được. N3 bị bỏ (không có vị trí trong protein), nên mọi mô hình trong lần chạy này, kể cả không ctx, dùng cùng hàng dương, N1, N2. Huấn luyện 1:5 mỗi loại (N1: 4,70 âm mỗi dương thực tế; N2: 4,45 vì thiếu), 8 epoch, tất cả dương train. Kiểm tra trên `test` và `ext_novel`. Khoảng tin cậy trong `metrics.csv` là bootstrap theo peptide, KHÔNG phản ánh biến thiên giữa seed (chưa đo): coi chênh lệch dưới khoảng 0,02 AUPRC là chưa kết luận được.

AUPRC (chance 0,050 / 0,071 / 0,052 / 0,053). Cột là tập kiểm tra; hàng là mô hình; huấn luyện N1 | huấn luyện N2:

| Mô hình | test N1 | test N2 | ext_novel N1 | ext_novel N2 |
|---|---|---|---|---|
| gine (one-hot) | 0,405 \| 0,401 | 0,537 \| 0,530 | 0,232 \| 0,220 | 0,274 \| 0,262 |
| gine ~flank=1 | 0,380 \| 0,382 | 0,512 \| 0,519 | 0,232 \| 0,233 | 0,271 \| 0,275 |
| gine #ctx | 0,446 \| 0,426 | 0,499 \| 0,545 | 0,292 \| 0,254 | 0,241 \| 0,278 |
| gine #ctx ~flank=1 | 0,440 \| 0,414 | 0,504 \| 0,533 | 0,285 \| 0,259 | 0,243 \| 0,277 |
| vgat #ctx (GATv2, không đặc trưng cạnh) | 0,506 \| 0,464 | 0,569 \| 0,586 | 0,315 \| 0,282 | 0,267 \| 0,310 |

Đọc kết quả (thận trọng, 1 seed):
- ESM C theo chuỗi protein có ích khi huấn luyện và kiểm tra cùng loại decoy (gine: test N1 0,405 sang 0,446; ext_novel N1 0,232 sang 0,292; test N2 train N2 0,530 sang 0,545). Khi huấn luyện N1 mà kiểm tra N2 thì ctx làm giảm (0,537 sang 0,499): mô hình có ctx hợp với loại decoy đã học nhiều hơn.
- Flank qua nút nối bằng cạnh không giúp (cả có và không ctx): không có lý do giữ trong mô hình chính nếu chưa có thiết kế khác.
- GINE không hơn GATv2: trên cùng #ctx, vgat hơn gine khoảng 0,04 đến 0,06 AUPRC ở `test`. Chưa có vgat one-hot để tách riêng "đồ thị" khỏi "ctx". Đề xuất ban đầu (GINE) chưa được kết quả ủng hộ; đặc trưng cạnh (so với `gine~edge=0`) chưa được chạy trong lần này.
- Dịch chuyển phân phối: `ext_novel` thấp hơn `test` rõ rệt (AUROC 0,81-0,86 so với 0,90-0,92). rec@P0,9 gần 0 ở mọi mô hình (tối đa 0,07).
- Chưa so với TransHLA, MHCrank hay công cụ có allele (thí nghiệm K); chưa chạy `gine~edge=0`, vgat không ctx, và nhánh có N3 (stage 1, `configs/af_v3_var.yaml`).

Lưu ý quy trình: N2 của train v3 chỉ có 4,45 âm mỗi dương (N1: 4,70), nên `train_ratio` lấy hết pool khi thiếu tới 20% và ghi cảnh báo. Embedding `ctx_emb.npy` (2,9 GB), `pca.npz` nằm trên Drive trong `data/processed/hla_af_v3/ctx/`; nhúng lại mất khoảng 25 phút trên T4.
