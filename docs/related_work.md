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
