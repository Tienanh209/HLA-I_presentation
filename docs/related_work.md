# Related research (allele-free HLA-I presentation)

Cập nhật 16/12/2026. Nguồn: PubMed, tìm kiếm web, các bài đã đọc tóm tắt. Cột "Xác nhận": **PM** = tiêu đề, năm, DOI lấy từ PubMed;
**URL** = DOI suy từ đường dẫn bài báo, chưa đối chiếu; **TK** = chỉ thấy trong kết quả tìm kiếm. Chưa bài nào được đọc toàn văn:
phải đọc lại phần methods trước khi trích số liệu hay nói "tốt hơn" / "chưa ai làm".

## 1. Khoảng trống

Tìm trên PubMed và web (không đầy đủ) **không thấy** bộ dự đoán trình diện HLA-I nhận chỉ peptide ("bất kỳ HLA nào"). Công trình gần nhất là
các mô hình **xử lý peptide** độc lập allele (MHCrank, phần AP của MHCflurry), và các mô hình trình diện đều **nhận allele**.

## 2. Dự đoán trình diện / gắn HLA-I, có allele (đối thủ khi so bằng max trên nhóm allele)

| Công trình | Ghi chú | Xác nhận |
|---|---|---|
| NetMHCpan-4.1 (Reynisson 2020) | trong `9mers/manuscript/references.bib`; cần giấy phép học thuật DTU | bib |
| NetMHCpan-4.2 (Nilsson 2025, Front Immunol), DOI 10.3389/fimmu.2025.1616113 | thêm dữ liệu EL, đặc trưng cấu trúc, transfer learning; huấn luyện trên hơn 1 triệu peptide BA+EL | URL, TK |
| MHCflurry 2.0 (O'Donnell 2020) | điểm trình diện + phần AP độc lập allele; huấn luyện với 99 decoy mỗi hit, cùng độ dài, cùng protein | bib, TK |
| HLAthena / Sarkizova 2020, DOI 10.1038/s41587-019-0322-9 | 185.000 peptide, 95 dòng đơn allele; gần như toàn bộ đã nằm trong IEDB (92,7% theo s1b) | PM |
| MixMHCpred 2.x (Gfeller) | theo allele | TK |
| BigMHC (Nat Mach Intell 2023), DOI 10.1038/s42256-023-00694-6 | tập test 45.409 ligand / 900.592 âm ngẫu nhiên, khoảng 1:20 | URL, TK |
| MUNIS (Nat Mach Intell 2024), DOI 10.1038/s42256-024-00971-y | PLM + encoder flank, 651.237 ligand HLA-I | URL, TK |
| HLABERT (Methods 2024), DOI 10.1016/j.ymeth.2024.01.016 | benchmark cho MHC chưa thấy và peptide mới | PM |
| TransHLA (GigaScience 2025), DOI 10.1093/gigascience/giaf008 | ESM2 + Transformer, mọi allele HLA-I | PM |
| PHLA-SiNet (Comput Biol Med 2025), DOI 10.1016/j.compbiomed.2025.111017 | embedding ESM cho peptide, mạng Siamese | PM |
| SiaScoreNet (Bioinform Adv 2025), DOI 10.1093/bioadv/vbaf248 | ESM + gộp điểm các công cụ | PM |
| BeitAI-pHLA (CSBJ 2026), DOI 10.34133/csbj.0220 | PLM + multi-instance learning cho dữ liệu đa allele | PM |
| pHLA-Bi-Mamba (BBRC 2026), DOI 10.1016/j.bbrc.2026.153729 | Mamba hai chiều, binding và EL | PM |
| ARDisplay-I (MCP 2026), DOI 10.1016/j.mcpro.2026.101560 | tách theo allele + học máy; dữ liệu PXD061101 | PM |

## 3. Xử lý peptide, độc lập allele (gần nhất với allele-free)

| Công trình | Ghi chú | Xác nhận |
|---|---|---|
| MHCrank (Lawrence & Ning 2022, Cell Rep Methods), DOI 10.1016/j.crmeth.2022.100293 | xác suất peptide được xử lý, học từ vùng flank; báo tốt hơn MHCflurry và NetMHCpan ở bài toán này | PM |
| MHCflurry 2.0, phần AP | CNN xử lý peptide, không cần allele | TK |
| NetCTLpan (Stranzl 2010), PMID 20379710 | proteasome, TAP, MHC; trọng số xử lý cố định cho mọi allele | URL |
| ImmunoBERT (Gasser & Bedran 2021), arXiv 2111.07137 | BERT với flank hai đầu | URL, TK |

## 4. PLM, đồ thị cho pMHC

| Công trình | Ghi chú | Xác nhận |
|---|---|---|
| "Improved prediction of MHC-peptide binding using protein language models" (2023), PMC10469926 | PLM cho binding | TK (tiêu đề) |
| "Continued domain-specific pre-training of protein language models for pMHC-I binding prediction", arXiv 2507.13077 | báo vượt NetMHCpan trên 25 allele phổ biến | TK |
| Graph-pMHC (Brief Bioinform 2024) | GNN cho MHC lớp II, cạnh có kiểu, đồ thị từ cấu trúc AlphaFold | TK |
| GIHP (Front Genet 2024) | GCN cho binding pan-specific | TK |

## 5. Benchmark và vấn đề đánh giá (khớp với luận điểm của bài: score phụ thuộc cách chọn decoy / split)

| Công trình | Ghi chú | Xác nhận |
|---|---|---|
| BenchMHC (NeurIPS 2026 listing) | cảnh báo 86–99% hit nằm trong proteome người, chỉ khoảng 12% decoy của tập NetMHCpan-4.1: mô hình khai thác khác biệt nguồn gốc. Decoy của ta lấy từ proteome nên tránh được lỗi này | TK |
| "Systematically benchmarking peptide-MHC binding predictors: from synthetic to naturally processed epitopes" (2018), PMC6224037 | benchmark 18 công cụ | TK |
| HLABERT (mục 2) | benchmark cho allele và peptide chưa thấy | PM |

## 6. Dữ liệu

| Nguồn | Ghi chú |
|---|---|
| IEDB MHC ligand export (Vita 2019) | nguồn chính của v1, v2, v3 |
| Sarkizova 2020 (MassIVE MSV000084172) | gần như đã có trong IEDB |
| Abelin 2017 (MSV000080527) | 16 allele đơn |
| PRIDE: PXD073207, PXD051538 | dùng làm `ext_test` (xem `scripts/data_pipeline/s1c_pride_extract.py`) |

## 7. Việc còn lại

- Đọc toàn văn: MHCrank, MHCflurry 2.0 (phần AP), MUNIS, BenchMHC, NetMHCpan-4.2, BigMHC; kiểm lại các mục chỉ có "URL" hoặc "TK".
- Tìm thêm (tìm kiếm chưa trả về): MixMHCpred 3.0, tập allele đại diện siêu nhóm HLA dùng làm benchmark của nhóm NetMHCpan.
- Tìm xem MHCrank có công bố mã và mô hình để chạy lại trên tập của ta.

## 8. Tỉ lệ dương:âm và cách chọn âm của các công trình (kiểm tra 16/12/2026)

Đọc phần methods qua WebFetch. **V** = số trong văn bản gốc; **TT** = số trong bản tóm tắt tự động của phần dài (chưa đối chiếu); **bậc 2** = suy từ bài khác.
Chưa đọc được: HLAthena/Sarkizova (PMC chặn bằng kiểm tra trình duyệt), MHCflurry 2.0 (bản bioRxiv đọc được hoá ra là bài RBM-MHC của Bravi và cộng sự, không phải MHCflurry), NetMHCpan-4.1 (số nằm ở Supplementary), HLABERT, PHLA-SiNet, MixMHCpred.

| Công trình | Cách chọn âm | Huấn luyện (dương:âm) | Đánh giá (dương:âm) | Chỉ số | Mức chắc chắn |
|---|---|---|---|---|---|
| NetMHCpan-4.2 (2025) | peptide tự nhiên ngẫu nhiên từ proteome, 8-14-mer đều theo độ dài, số âm = 5 lần số ligand của độ dài phổ biến nhất mỗi mẫu | EL: 792.905 : 16.556.256 (khoảng 1:21) | PPV với N = số dương mỗi mẫu; AUC, AUC0.1; epitope IEDB 2.298:8.323 (1:3,6) | AUC, AUC0.1, PPV | TT |
| NetMHCpan-4.1 (2020) | "decoy" mô tả ở Supplementary (chưa đọc) | không nêu | PPV: N = 0,95 lần số ligand (V) | AUC, AUC0.1, PPV | V (PPV), còn lại chưa biết |
| BigMHC (2023) | peptide pMHC ngẫu nhiên ("decoy"); cách tạo không nêu | 259.298 : 15.065.287 (khoảng 1:58) | **test EL: 45.409 : 900.592, 36 allele (khoảng 1:19,8)** | AUROC, AUPRC, PPVn | V |
| MUNIS (2024-25) | decoy ngẫu nhiên từ Swiss-Prot, 8-15 aa; có flank 5+5 | **1:5** (651.237 : 3.701.209) | **1:5** (41.725 : 208.625, tập Pyke, 24 allele) | average precision (AUPRC), ROC-AUC | V (1:5), TT còn lại |
| TransHLA (2025) | đoạn ngẫu nhiên từ protein nguồn (qua DIAMOND), CD-HIT 0,8 | **1:1** (459.442 : 459.442) | test IEDB không nêu rõ; ca ngoài 1:1; bền vững 1:4 | ACC, F1, MCC, AUROC | V (huấn luyện), TT (phần còn lại) |
| MHCrank (2022) | **99 decoy mỗi hit**, cùng độ dài, cùng protein (theo O'Donnell); huấn luyện lọc 2% ái lực cao | khoảng 1:1,27 | **test 27.007 hit x 99 decoy (khoảng 1:136 sau khử trùng)**; thử 1:50, 1:20 | AUC, precision@k, NDCG@k | TT |
| MHCflurry 2.0 (2020) | 99 decoy mỗi hit, cùng độ dài, cùng protein | không rõ | 1:99 | PPV | bậc 2 (qua MHCrank) |
| RBM-MHC (Bravi 2020, bioRxiv) | peptide "generic" ngẫu nhiên từ proteome, phân bố độ dài khớp | chỉ học trên dương | **1:99 và 1:999**; ROC với 5000 generic | PPV, AUC | V |
| HLAthena (Sarkizova 2020) | chưa đọc | chưa đọc | chưa đọc | PPV | chưa biết |

**Nhận xét cho thiết kế:**
- **Không có tỉ lệ chuẩn:** khoảng 1:1 (TransHLA), 1:5 (MUNIS), khoảng 1:20 (NetMHCpan, BigMHC), 1:99 (MHCflurry, MHCrank), 1:999 (RBM-MHC). AUPRC và PPV phụ thuộc tỉ lệ; AUROC thì không.
- **Test của ta (v3):** mỗi loại decoy khoảng 1:20 (N1 19,2; N3 20; N2 13) và `ext_test` 1:18 đến 1:20, nên khớp tập test NetMHCpan-4.1 / BigMHC (khoảng 1:20), là hai đối thủ chính.
- **So ở tỉ lệ khác:** đánh giá lại bằng trọng số cho âm (`metrics.curves` có tham số `w`) ở 1:1, 1:5 (MUNIS), 1:20 (NetMHCpan, BigMHC), 1:99 (MHCflurry, MHCrank). Hạ xuống (1:1, 1:5) thì chính xác; nâng lên 1:99 chỉ là ước lượng (phương sai lớn). Muốn 1:99 thật thì phải sinh thêm decoy, tốn kém.
- **Loại âm khác nhau:** MHCflurry và MHCrank dùng âm cùng protein (giống N2 của ta); NetMHCpan và MUNIS dùng âm ngẫu nhiên từ proteome (giống N1). Báo cáo N1 và N2 riêng, không gộp.
- **Chỉ số PPV:** NetMHCpan-4.1 dùng N = 0,95 lần số ligand; NetMHCpan-4.2 dùng N = số ligand; nên báo PPV ở cả hai cách.
- **Rò rỉ dữ liệu của công cụ ngoài:** BigMHC báo MHCflurry 2.0, MixMHCpred 2.2 và HLAthena đã huấn luyện trên phần lớn ligand của tập test, nên không đánh giá chúng ở đó; MUNIS thêm tập "cleaned". NetMHCpan-4.2 thêm 41 tập EL mới (9 công bố), không nêu tên. Vì vậy `ext_test` mới là phép so sạch nhất.
