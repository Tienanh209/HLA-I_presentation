# Related research (allele-free HLA-I presentation)

Khảo sát 16/12/2026. **Phạm vi: bài đã xuất bản qua phản biện.** Preprint chỉ để tham khảo (mục 9).
Nguồn: PubMed và PMC (kết nối PubMed), chạy bằng ba lượt tra song song theo ba mảng (không cần allele / có allele / benchmark và dữ liệu).
Tra cứu không đầy đủ: PubMed không phủ hết bài máy học; nhiều truy vấn nhiều điều kiện trả về rỗng.

**Mức xác nhận** (cột "Đọc"):
- **PM** = tiêu đề, tạp chí, năm, DOI, PMID lấy từ bản ghi PubMed.
- **FT-t** = mình đọc toàn văn PMC (BigMHC, MUNIS, MHCrank một phần, TransHLA, Zanzotto 2026).
- **FT-a** = agent đọc toàn văn, mình chưa đối chiếu lại.
- **AB** = chỉ đọc tóm tắt. Không trích số từ các bài này.
- **U** = chưa kiểm.

## 1. Kết luận của khảo sát

1. **Có một công cụ allele-free thật sự đã công bố: TransHLA** (GigaScience 2025). Chỉ nhận peptide, ESM2 + Transformer + CNN, không flank, dương lấy từ IEDB, âm là đoạn ngẫu nhiên từ chính protein nguồn, tỉ lệ 1:1. Kết luận cũ của dự án "chưa thấy bộ dự đoán chỉ từ peptide" **sai** và đã bỏ. TransHLA là đối thủ trực tiếp số 1.
2. **Nhóm xử lý peptide, không cần allele, có flank:** MHCrank (Cell Rep Methods 2022) và phần AP của MHCflurry 2.0 là nhóm gần nhất về đầu vào (peptide + flank). Điểm khác: chúng chỉ mô hình phần xử lý, decoy của MHCrank còn được lọc chỉ giữ peptide có ái lực dự đoán cao (top 2%), nên đo "xử lý với điều kiện gắn mạnh", không phải trình diện đầy đủ.
3. **Bằng chứng độc lập rằng mô hình chỉ peptide đạt điểm cao:** Zanzotto 2026 (npj Syst Biol Appl) thấy bỏ allele khỏi TAPE/TransPHLA gần như không giảm điểm (AUROC khoảng 0,94 so với 0,95 sau khử trùng peptide), và coi đó là dấu hiệu artifact của dữ liệu. Đây là cảnh báo trực tiếp cho thiết kế decoy của ta (mục 5).
4. **Không thấy** mô hình dùng peptide + flank, huấn luyện trên ligand khối phổ đa allele, đánh giá bằng tách theo cụm protein, tách theo thời gian và tập ngoài PRIDE, với ba loại decoy. Chỗ đứng của bài nằm ở đây (thiết kế đánh giá và dữ liệu), không nằm ở chỗ "đầu tiên chỉ từ peptide".
5. **Công cụ có allele chấm max trên nhóm allele** đã có tiền lệ trong chính bài TransHLA (mục 3) và MixMHCpred 3.0 (mục 4).

## 2. Allele-free và gần allele-free (đối thủ trực tiếp)

| Công trình | Tạp chí, năm | DOI | PMID | Đầu vào | Dữ liệu và âm (như bài nêu) | Số chính (chỉ khi đã đọc) | Mã | Đọc |
|---|---|---|---|---|---|---|---|---|
| **TransHLA** | GigaScience 2025 | 10.1093/gigascience/giaf008 | 40036690 | peptide 8-14 aa, không flank, không allele; ESM2 | dương: IEDB "MHC ligand", người, kết quả dương (gồm cả nguồn không phải khối phổ thuần). âm: đoạn ngẫu nhiên của chính protein nguồn (qua DIAMOND), CD-HIT 0,8. 459.442 dương : 459.442 âm (1:1), chia 7:1:2 ngẫu nhiên | IEDB test (92.347 dương HLA-I): AUC 0,9195, ACC 84,72%. Case study (21.387 epitope HLA-I ngoài từ CEDAR, VDJdb, ImmuneCode, dbPepNeo + số đoạn ngẫu nhiên bằng nhau, 1:1): ACC TransHLA 83,09; MHCflurry 82,96; NetMHCpan-4.1 81,08; MixMHCpred 79,27 (chấm "gắn ít nhất 1 allele"). Thử 1:4: ACC 84,75% | github.com/SkywalkerLuke/TransHLA, MIT | FT-t |
| **MHCrank** | Cell Rep Methods 2022 | 10.1016/j.crmeth.2022.100293 | 36160050 | peptide + flank N/C (5 aa), không allele | cùng dữ liệu với MHCflurry-AP; 99 decoy mỗi hit cùng độ dài, cùng protein, huấn luyện chỉ giữ decoy ái lực dự đoán top 2% | AUC trung bình 0,9153 (C-top2) so với NetMHCpan-4.0-EL 0,9050; test 20 thí nghiệm giữ riêng, 2.409.183 peptide, 0,73% hit; thử 1:50, 1:20: AUC không đổi | Zenodo 10.5281/zenodo.6999030 (TF 2.2.1, Python 3.6) | FT-t, FT-a |
| **MHCflurry 2.0, phần AP** | Cell Syst 2020 | 10.1016/j.cels.2020.06.010 | 32711842 | peptide + flank | AP học phân biệt ligand khối phổ với peptide không quan sát, trong số peptide đã dự đoán gắn mạnh; chi tiết 99 decoy mỗi hit là bậc 2 qua MHCrank | chưa đọc | github.com/openvax/mhcflurry | AB |
| **DeepLigand** | Bioinformatics 2019 | 10.1093/bioinformatics/btz330 | 31510651 | mô hình đầy đủ cần allele; **bản "Embedding-Only" không có MHC** | dữ liệu O'Donnell, 8-15-mer, 100 decoy mỗi hit (cùng transcript, trọng số biểu hiện); ELMo tiền huấn luyện trên ligand | đầy đủ: auROC 0,979, auPRC 0,887; số của Embedding-Only chỉ nằm trong hình, chưa đọc | github.com/gifford-lab/DeepLigand | FT-a |
| NetCleave | Sci Rep 2021 | 10.1038/s41598-021-92632-y | 34162981 | peptide, phía C-terminal | IEDB; decoy là hai vị trí cạnh điểm cắt thật | AUC khoảng 0,87 (lớp I) | github.com/pepamengual/NetCleave | FT-a |
| NetChop (Kesmir 2002; 3.0 Nielsen 2005) | Protein Eng 2002; Immunogenetics 2005 | 10.1093/protein/15.4.287; 10.1007/s00251-005-0781-7 | 11983929; 15744535 | ngữ cảnh điểm cắt | cắt proteasome | 65% điểm cắt, 85% điểm không cắt đúng (tóm tắt) | web | AB |
| NetCTLpan | Immunogenetics 2010 | 10.1007/s00251-010-0441-4 | 20379710 | pan allele cho phần gắn; trọng số cắt và TAP cố định cho mọi allele | ligand và epitope CTL | chưa đọc | web | AB |
| TAP: Besser và Louzoun; DeepTAP | Immunogenetics 2018; Comput Biol Med 2023 | 10.1007/s00251-018-1054-6; 10.1016/j.compbiomed.2023.107247 | 29492592; 37454505 | peptide, không allele | peptide gắn TAP | chưa đọc | DeepTAP: github.com/zjupgx/deeptap | AB |
| Zanzotto và cộng sự (cảnh báo artifact) | npj Syst Biol Appl 2026 | 10.1038/s41540-026-00776-2 | 42481507 | TAPE và TransPHLA bỏ hoặc xáo allele | dữ liệu CARMEN, decoy cùng độ dài cùng protein, 1:1 và 1:5 | TAPE chỉ peptide AUROC 0,997 (1:1), 0,996 (1:5); sau khử trùng peptide 0,938 và 0,941 so với 0,946 và 0,954 khi có HLA; MHCflurry 0,876 và 0,844 | không thấy | FT-t |

**Liên quan theo cấp gen / vùng protein (không phải bộ chấm peptide):**

| Công trình | Tạp chí, năm | DOI | PMID | Điều đã biết | Đọc |
|---|---|---|---|---|---|
| Pearson và cộng sự, peptide MHC-I đến từ vùng chọn lọc của hệ gen | J Clin Invest 2016 | 10.1172/JCI88590 | 27841757 | 25.270 MAP từ B cell của 18 người; 41% gen biểu hiện không cho MAP nào, 59% cho tối đa 64 | AB |
| Müller và cộng sự, "hotspots" trình diện | Front Immunol 2017 | 10.3389/fimmu.2017.01367 | 29104575 | vùng được trình diện qua nhiều allele; 15.422 nhóm protein, 131.402 peptide | AB |
| Bassani-Sternberg và cộng sự, mức protein và tốc độ thoái hóa | Mol Cell Proteomics 2015 | 10.1074/mcp.M114.042812 | 25576301 | mức biểu hiện protein liên quan mạnh đến trình diện | AB |
| HLApollo, mô hình ESM_MHC-I cấp gen | Nat Commun 2024 | 10.1038/s41467-024-54887-7 | 39737928 | có mô hình nhúng protein nguồn, không cần allele (số riêng chưa đọc) | FT-a |

## 3. Cách so với công cụ có allele (max trên nhóm allele)

- **Tiền lệ:** TransHLA (bảng trên) chấm một peptide là "dương" nếu gắn ít nhất 1 allele chính, và so với MHCflurry, NetMHCpan-4.1, MixMHCpred bằng cách đó. MixMHCpred 3.0 (Genome Med 2025) chấm một mẫu bằng allele tốt nhất: %Rank_bestAllele (MixMHCpred), %Rank_EL thấp nhất (NetMHCpan), presentation_percentile (MHCflurry), BigMHC_EL cao nhất; âm gấp 4 lần (người).
- **Rò rỉ dữ liệu huấn luyện của công cụ ngoài:** BigMHC không so MHCflurry-2.0, MixMHCpred-2.2, HLAthena trên tập EL vì chúng đã huấn luyện trên phần lớn ligand của tập test (FT-t). HLApollo báo 34,9% dương của tập test nằm trong dữ liệu huấn luyện của NetMHCpan-4.1-EL, 43,24% của MixMHCpred 2.2 (FT-a). MUNIS báo hơn 65% dương nằm trong dữ liệu của các công cụ trước (FT-t). Vì vậy cần đếm trùng peptide giữa `test` của ta và dữ liệu từng công cụ, và dùng `ext_novel` làm tập so chính.

## 4. Công cụ có allele (để so bằng max trên nhóm allele)

| Công cụ | Tạp chí, năm | DOI | PMID | Allele, flank | Huấn luyện và âm | Tập test và tỉ lệ | Số chính | Sẵn có | Đọc |
|---|---|---|---|---|---|---|---|---|---|
| NetMHCpan-4.1 | Nucleic Acids Res 2020 | 10.1093/nar/gkaa379 | 32406916 | pan, 8-14 (mặc định 8-11), không flank | 13.245.212 điểm dữ liệu, 250 MHC-I, BA + EL gồm đa allele (NNAlign_MA); công thức decoy nằm ở Supplementary, chưa đọc | test EL đơn allele; tỉ lệ chưa xác nhận | PPV trung vị 0,8291 (N = 0,95 lần số ligand) so với 4.0 0,7940, MixMHCpred 0,7911, MHCflurry 0,7256 | web DTU; điều khoản giấy phép chưa xác minh | FT-a |
| NetMHCpan-4.0 | J Immunol 2017 | 10.4049/jimmunol.1700893 | 28978689 | pan, BA + EL | chưa kiểm | chưa kiểm | chưa đọc | chưa kiểm | AB |
| NetMHCpan-4.2 | Front Immunol 2025 | 10.3389/fimmu.2025.1616113 | chưa tra | pan | EL 792.905 : 16.556.256 (khoảng 1:21) theo bản tóm tắt tự động, chưa đối chiếu | — | — | — | U |
| MHCflurry 2.0 | Cell Syst 2020 | 10.1016/j.cels.2020.06.010 | 32711842 | pan, flank tùy chọn | chưa đọc | chưa đọc | chưa đọc | mã mở | AB |
| HLAthena | Nat Biotechnol 2020 | 10.1038/s41587-019-0322-9 | 31844290 | theo allele và độ dài + pan; flank cho khả năng cắt | 95 dòng đơn allele, hơn 185.000 peptide; âm = peptide ngẫu nhiên của proteome người, huấn luyện cân bằng 10 lần số hit | test 1:999 (PPV top 0,1%), và 1:10.000 (PPV ở recall 40%) | PPV gấp 1,5 đến 2,7 lần các công cụ khác | mhc.tools, chỉ nghiên cứu | FT-a |
| MixMHCpred 2.2 | Cell Syst 2023 | 10.1016/j.cels.2022.12.002 | 36603583 | theo allele | chưa đọc | chưa đọc | chưa đọc | chưa kiểm | AB |
| MixMHCpred 3.0 | Genome Med 2025 | 10.1186/s13073-025-01450-8 | 40114147 | pan, 8-14, không flank | 511.553 ligand, 143 allele; âm ngẫu nhiên từ proteome người | 1:4 và 1:99 (bỏ một allele); đa mẫu với 4 lần âm | vượt NetMHCpan-4.1 và MHCflurry-2.0 về AUC (số chỉ nằm trong hình) | github.com/GfellerLab/MixMHCpred; giấy phép chưa xác minh | FT-a |
| BigMHC | Nat Mach Intell 2023 | 10.1038/s42256-023-00694-6 | 37829001 | pan (30 vị trí), không flank, tối thiểu 8 | 259.298 : 15.065.287 (khoảng 1:58), 149 allele | 45.409 : 900.592 (khoảng 1:20), 36 allele | AUROC 0,9733, AUPRC 0,8779 (trung bình theo allele), NetMHCpan-4.1 0,9496 / 0,8329 | mã mở, repo khoảng 5 GB, cài từ nguồn | FT-t |
| MUNIS | Nat Mach Intell 2025 | 10.1038/s42256-024-00971-y | 40008296 | pan, ESM-2 8M tinh chỉnh + LSTM flank 5 aa mỗi đầu | 651.237 ligand, 205 allele; âm Swiss-Prot 1:5 | Pyke: 41.725 : 208.625 (1:5), 24 allele | AP trung vị 0,952; ROC-AUC 0,980; tập đã làm sạch 0,894 | mã chưa xác định | FT-t |
| HLApollo | Nat Commun 2024 | 10.1038/s41467-024-54887-7 | 39737928 | pan, giải đa allele, flank 5 aa | 953.693 bộ {peptide, kiểu gen}; âm từ proteome người, 500 bộ âm đổi mỗi epoch | BM1 1:99 (19.740 dương); BM2 1:4999 | AP 74,83% trên BM1, hơn BigMHC 12,65% | chưa kiểm | FT-a |
| EDGE | Nat Biotechnol 2018 | 10.1038/nbt.4313 | 30556813 | có HLA | HLA-peptidome khối u + biểu hiện | — | "đến gấp 9 lần PPV" (tóm tắt) | Gritstone | AB |
| NNAlign_MA | Mol Cell Proteomics 2019 | 10.1074/mcp.TIR119.001658 | 31578220 | đa allele (nhãn giả) | — | — | — | — | AB |
| MixMHCp | PLoS Comput Biol 2017 | 10.1371/journal.pcbi.1005725 | 28832583 | không giám sát, tách motif | — | — | — | — | AB |
| HLABERT, PHLA-SiNet, pHLA-Bi-Mamba, MHCSeqNet, ACME, TransPHLA | Methods 2024; Comput Biol Med 2025; BBRC 2026; BMC Bioinform 2019; Bioinformatics 2019; Nat Mach Intell 2022 (U) | 10.1016/j.ymeth.2024.01.016; 10.1016/j.compbiomed.2025.111017; 10.1016/j.bbrc.2026.153729; 10.1186/s12859-019-2892-4; 10.1093/bioinformatics/btz427 | 38295891; 40896909; 42013547; 31138107; 31120490 | pan, mô hình gắn (affinity) hoặc EL | chưa đọc | chưa đọc | chưa đọc | đa số có mã | AB (TransPHLA: chưa tìm thấy trong PubMed) |

## 5. Benchmark, âm, tỉ lệ, rò rỉ

| Công trình | Tạp chí, năm | DOI | PMID | Điều đáng chú ý | Đọc |
|---|---|---|---|---|---|
| Zhao và Sher, benchmark 18 công cụ pMHC | PLoS Comput Biol 2018 | 10.1371/journal.pcbi.1006457 | 30408041 | công cụ huấn luyện trên EL tốt hơn công cụ chỉ BA trên ligand tự nhiên; tỉ lệ dự đoán sai khác nhiều theo allele và tập | AB |
| Hashemi và cộng sự, PLM cho gắn MHC-peptide | Front Bioinform 2023 | 10.3389/fbinf.2023.1207380 | 37663788 | ESM2-3B tinh chỉnh toàn bộ; PPV ở 1:19: NetMHCpan 0,791, ESM2-3B 0,844; ở 1:99: 0,671 và 0,753; AUC-ROC 0,950 so với 0,976. PPV đổi theo tỉ lệ | FT-a |
| Wang và cộng sự, đánh giá 17 mô hình HLA-I | Genomics Proteomics Bioinformatics 2026 | 10.1093/gpbjnl/qzag096 | 42704690 | hơn 290.000 peptide, 44 allele; mô hình huấn luyện trên EL hơn mô hình BA; self-attention (STMHCpan, BigMHC) tốt nhất. Chưa rõ họ có kiểm soát decoy và rò rỉ | AB |
| Chen và cộng sự, DDA-PASEF | Mol Cell Proteomics 2026 | 10.1016/j.mcpro.2025.101492 | 41423049 | phần mềm định danh khác nhau cho kết quả khác nhau ở FDR 1% | AB |
| Zanzotto và cộng sự | npj Syst Biol Appl 2026 | 10.1038/s41540-026-00776-2 | 42481507 | xem mục 2; trùng peptide giữa train và test làm tăng điểm | FT-t |
| BenchMHC | danh sách NeurIPS 2026 (chưa rõ phải bài đã xuất bản) | — | — | cảnh báo 86-99% hit nằm trong proteome người, chỉ khoảng 12% decoy của tập NetMHCpan-4.1; chưa tìm thấy trong PubMed | U |

Tỉ lệ dương:âm đã đọc từ văn bản gốc:

| Công trình | Âm | Huấn luyện | Test | Chỉ số |
|---|---|---|---|---|
| TransHLA | đoạn ngẫu nhiên cùng protein | 1:1 | 1:1 (thử 1:4) | ACC, F1, MCC, AUC |
| MUNIS | Swiss-Prot ngẫu nhiên | 1:5 | 1:5 | AP, ROC-AUC |
| MixMHCpred 3.0 | proteome người ngẫu nhiên | — | 1:4, 1:99 | AUC, v.v. |
| BigMHC | ngẫu nhiên | khoảng 1:58 | khoảng 1:20 | AUROC, AUPRC, PPVn |
| Hashemi (NetMHCpan test) | ngẫu nhiên | — | 1:19, 1:99 | PPV, AUC |
| MHCrank, MHCflurry 2.0 | cùng protein, cùng độ dài (huấn luyện MHCrank chỉ giữ decoy top 2% ái lực) | khoảng 1:1,27 | 1:99 (thử 1:50, 1:20) | AUC, precision@k, NDCG@k |
| HLApollo | ngẫu nhiên từ proteome, đổi bộ âm | — | 1:99 (BM1), 1:4999 (BM2) | AP |
| HLAthena | ngẫu nhiên từ proteome | cân bằng 10 lần | 1:999, 1:10.000 | PPV |
| NetMHCpan-4.1 | công thức ở Supplementary (chưa đọc) | — | PPV với N = 0,95 lần số ligand | PPV |

Nhận xét: không có tỉ lệ chuẩn (từ 1:1 đến 1:4999); AUROC không đổi khi đổi tỉ lệ, còn AUPRC và PPV thì đổi. Bài của ta báo 1:1, 1:5, 1:10, 1:20 bằng trọng số âm (mục 6.10 của `docs/journal_plan.md`). TransHLA (1:1, cùng protein, tách ngẫu nhiên) dễ cho điểm cao nhờ trùng peptide giữa các tập; đó là chỗ thiết kế đánh giá của ta khác.

## 6. Mô hình PLM, đồ thị, chuyển tiếp

| Công trình | Tạp chí, năm | DOI | PMID | Ghi chú | Đọc |
|---|---|---|---|---|---|
| MUNIS, TransHLA, HLApollo, Hashemi | xem trên | | | PLM tinh chỉnh (MUNIS: ESM-2 8M tinh chỉnh toàn bộ, ablation cho thấy tiền huấn luyện giúp ích; Hashemi: ESM2 tinh chỉnh toàn bộ). **Không thấy bài nào so PLM đóng băng với tinh chỉnh cho trình diện HLA-I** | FT-t, FT-a |
| GraphMHC | PLoS One 2024 | 10.1371/journal.pone.0291223 | 38536842 | GNN trên đồ thị phân tử (mức nguyên tử), không phải vị trí peptide | AB |
| IMGT/RobustpMHC | Brief Bioinform 2024 | 10.1093/bib/bbae552 | 39504482 | Perceiver trên chuỗi MHC đầy đủ; nêu mô hình khái quát kém giữa các tập | AB |
| BERTMHC | Bioinformatics 2021 | 10.1093/bioinformatics/btab422 | 34096999 | lớp II; tiền huấn luyện giúp ích | AB |
| PRIME | Cell Rep Med 2021 | 10.1016/j.xcrm.2021.100194 | 33665637 | miễn dịch, không phải trình diện | AB |

## 7. Dữ liệu và nhãn khối phổ

| Công trình | Tạp chí, năm | DOI | PMID | Điều đáng chú ý | Đọc |
|---|---|---|---|---|---|
| IEDB 2018 và 2024 | NAR 2019; NAR 2025 | 10.1093/nar/gky1006; 10.1093/nar/gkae1092 | 30357391; 39558162 | nguồn dương chính | AB |
| SysteMHC Atlas v2.0 | NAR 2024 | 10.1093/nar/gkad1068 | 38000392 | 7190 tệp MS, 303 allotype, khoảng 1,0 triệu peptide HLA-I khác nhau; có PTM | AB |
| HLA Ligand Atlas | J Immunother Cancer 2021 | 10.1136/jitc-2020-002071 | 33858848 | 227 mẫu mô lành; bản đầu 51 allotype, 90.428 ligand HLA-I | AB |
| Sarkizova, HLAthena | Nat Biotechnol 2020 | 10.1038/s41587-019-0322-9 | 31844290 | 95 dòng đơn allele, hơn 185.000 peptide; 92,7% đã nằm trong IEDB | AB, FT-a |
| Wilhelm và cộng sự, Prosit | Nat Commun 2021 | 10.1038/s41467-021-23713-9 | 34099720 | nhiều định danh hơn; ước tính 87% peptide spliced được đề xuất có thể sai | AB |
| Wacholder và cộng sự | Nat Commun 2026 | 10.1038/s41467-025-68002-x | 41559053 | peptide từ vùng không chú giải: 96% chỉ có ở một nghiên cứu | AB |
| Kaabinejadian và cộng sự, MHCMotifDecon | Front Immunol 2022 | 10.3389/fimmu.2022.835454 | 35154160 | chất nhiễm trong immunopeptidome (bản này về lớp II, chưa xác nhận bản lớp I) | AB |
| Gfeller và cộng sự, phân bố độ dài | J Immunol 2018 | 10.4049/jimmunol.1800914 | 30429286 | ligand phần lớn 8-12 aa; phân bố độ dài khác nhau theo allele | AB |

Không tìm thấy bài chuyên về: khác biệt decoy so với hit (nguồn gốc proteome) ngoài lời tự nêu của BigMHC; rò rỉ mức peptide so với mức protein ngoài Zanzotto 2026; thiên lệch phát hiện khối phổ riêng cho ligand HLA.

## 8. Hệ quả cho thiết kế và so sánh

- **Baseline bắt buộc (allele-free):** TransHLA (mã MIT, huấn luyện lại được; nên chạy cả bản công bố và bản huấn luyện lại trên `train` của v3), MHCrank (chạy với flank), phần AP của MHCflurry 2.0.
- **Baseline có allele (max trên nhóm allele cố định):** MHCflurry 2.0 (miễn phí), NetMHCpan-4.1/4.2 (cần giấy phép DTU, bạn chưa đăng ký), MixMHCpred 3.0, BigMHC (nặng), MUNIS (nếu tìm được mã).
- **Tập so chính:** `ext_novel`; báo `test` kèm đếm trùng peptide với dữ liệu huấn luyện từng công cụ.
- **Điểm khác với TransHLA phải nêu rõ:** flank 5 aa; huấn luyện chỉ trên ligand khối phổ; tách theo cụm protein và theo thời gian; tập ngoài PRIDE; ba loại decoy, báo riêng; tỉ lệ 1:5 đến 1:20; khử trùng peptide.
- **Phải làm để tránh lỗi của Zanzotto:** kiểm trùng peptide giữa các tập (đã có bộ lọc ở pipeline), và phân tích mô hình ở tập con đã gán allele để xem có bị thiên lệch theo allele.

## 9. Preprint và tài liệu chưa xuất bản (chỉ tham khảo)

- Valeria và Karchin, "Do Pseudosequences Matter in Neoantigen Prediction?", bioRxiv 2025, 10.64898/2025.12.09.693250 (PMID 41427271).
- RBM-MHC (Bravi và cộng sự), bioRxiv: 1:99 và 1:999, chỉ học trên dương.
- ImmunoBERT (Gasser và Bedran, arXiv 2111.07137): flank hai đầu, cần allele; không có bản ghi PubMed.
- "Continued domain-specific pre-training of protein language models for pMHC-I binding prediction", arXiv 2507.13077.
- BenchMHC (NeurIPS 2026 listing): chưa rõ trạng thái xuất bản.

## 10. Việc còn lại

- Đọc toàn văn các bài chỉ mới đọc tóm tắt trước khi trích số: MHCflurry 2.0, MixMHCpred 2.2, NetMHCpan-4.2 (số liệu 1:21 trong bảng đang là bậc 2), EDGE.
- Kiểm: mã và trọng số của MUNIS, repo MHCrank, giấy phép MixMHCpred, BigMHC và NetMHCpan.
- Tìm xem TransPHLA (Nat Mach Intell 2022) có trong PubMed không; ImmunoBERT đã công bố ở tạp chí nào.
- Mở rộng tìm kiếm: nhắm vào bioRxiv, arXiv và Google Scholar cho 2025-2026 (preprint, chỉ để tham khảo).
