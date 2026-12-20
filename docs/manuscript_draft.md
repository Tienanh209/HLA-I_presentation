# [Bản nháp tiếng Việt] Dự đoán trình diện HLA lớp I không phụ thuộc allele bằng ESM-C 600M ngữ cảnh protein nguồn và mạng EGAT nhận biết cạnh

> **Ghi chú biên tập.** HLA-AF811 là giao thức đánh giá trên các tập mẫu chuẩn hóa từ pool nguồn `hla_af_v3`. ProtFE-GAT là mô hình ESM-C 600M ngữ cảnh protein nguồn kết hợp EGAT với vùng flank trên cạnh. [Giao thức và cấu hình thí nghiệm](af811.md)

---

## Tựa đề đề xuất

- **Lựa chọn 1:** _`ProtFE-GAT`: Source-protein contextual PLM with edge-aware graph attention for allele-free HLA class I peptide presentation prediction_
- **Lựa chọn 2:** _Benchmarking source-protein context for allele-free HLA class I presentation with HLA-AF811 and ProtFE-GAT_

---

## Tóm tắt (Abstract)

Dự đoán khả năng peptide được trình diện tự nhiên bởi phân tử kháng nguyên bạch cầu người lớp I (HLA-I) là bước nền tảng trong thiết kế vắc-xin và liệu pháp miễn dịch ung thư. Tuy nhiên, phần lớn công cụ hiện nay yêu cầu đầu vào allele HLA tường minh, dẫn đến việc phải loại bỏ hơn một nửa số ligand khối phổ tế bào người trong cơ sở dữ liệu IEDB vốn thiếu độ phân giải allele bốn chữ số (54,3% trên tập 8–11-mer người, tier ≤ 1). Trong khi đó, các mô hình không phụ thuộc allele (allele-free) hiện có chủ yếu được đánh giá trên tập chia ngẫu nhiên cân bằng 1:1 mà không tách cụm tương đồng protein nguồn, tạo nguy cơ phóng đại hiệu năng do rò rỉ dữ liệu.

Trong công trình này, chúng tôi xây dựng HLA-AF811, một bộ dữ liệu và giao thức đánh giá trình diện HLA-I không phụ thuộc allele cho peptide người dài 8–11 acid amin. Giao thức phân chia theo cụm protein nguồn, huấn luyện ở tỷ lệ dương:âm 1:5 và đánh giá ở 1:10. N1 lấy decoy từ cùng protein nguồn, còn N2 lấy từ protein khác. Tập kiểm tra ngoài từ PRIDE gồm peptide chưa có và peptide đã có trong bản chụp IEDB. Chúng tôi đề xuất ProtFE-GAT, kết hợp PLM đóng băng trên toàn chuỗi protein nguồn với mạng chú ý đồ thị nhận biết cạnh. Mô hình hỗ trợ peptide có độ dài biến thiên và tích hợp biểu diễn của vùng flank hai đầu vào đặc trưng cạnh. Thiết kế thực nghiệm gồm so sánh với baseline công bố, phân tích ablation, so sánh mô hình ngôn ngữ protein và bộ phân loại, cùng các phép kiểm tra độ bền theo loại decoy, độ dài và tỷ lệ dương:âm.

---

## 1. Giới thiệu (Introduction)

Hệ thống trình diện kháng nguyên HLA lớp I (HLA-I) gắn các peptide nội sinh (chủ yếu dài 8–11 acid amin) và đưa lên bề mặt tế bào để tế bào T CD8+ nhận diện. Khả năng dự đoán chính xác peptide nào thực sự được xử lý và trình diện tự nhiên từ proteome có vai trò then chốt trong phát hiện neoantigen ung thư, thiết kế vắc-xin peptide và phân tích bệnh tự miễn (Hình 1).

![Hình 1 — Con đường xử lý và trình diện kháng nguyên HLA lớp I](figures/hla_i_antigen_presentation.svg)

**\*Hình 1.** Con đường xử lý và trình diện kháng nguyên qua HLA lớp I: (1) protein nội bào bị proteasome cắt thành peptide trong bào tương; (2) peptide được vận chuyển vào lưới nội chất (ER) qua TAP; (3) peptide được nạp lên phân tử HLA-I; (4) phức hợp peptide–HLA-I được đưa ra bề mặt tế bào để tế bào T CD8+ nhận diện qua TCR.\*

Nhờ dữ liệu khối phổ miễn dịch (immunopeptidomics), các công cụ pan-allele thế hệ mới như NetMHCpan-4.1/4.2, MHCflurry 2.0, HLAthena, BigMHC, MixMHCpred 3.0, HLApollo và MUNIS đạt hiệu năng cao khi biết trước kiểu gen HLA. Tuy nhiên, ràng buộc **phải truyền allele HLA cụ thể** mang lại hai hạn chế lớn ở quy mô dữ liệu quần thể:

1. **Mất mát phần lớn dữ liệu khối phổ đa allele chưa phân giải:** Trong bản xuất IEDB MHC ligand (tháng 12/2026), trên tập 8–11-mer từ tế bào người (tier ≤ 1) có 732.271 peptide dương duy nhất, nhưng **397.431 peptide (54,3%)** chỉ được chú thích ở mức `"HLA class I"` hoặc serotype mà chưa gán allele bốn chữ số. Các quy trình huấn luyện chỉ lấy dữ liệu đơn allele hoặc dựa vào công cụ giải chập (deconvolution) có nguy cơ bỏ phí lượng lớn tín hiệu trình diện thực tế hoặc tạo vòng tròn phụ thuộc vào chính các công cụ dự đoán trước đó.
2. **Thiên lệch thiết kế đánh giá ở hướng allele-free hiện có:** TransHLA-I (GigaScience 2025) là công cụ allele-free đã công bố gần nhất sử dụng ESM-2 chỉ trên chuỗi peptide ngắn mà không dùng vùng flank, được huấn luyện/đánh giá với âm tính từ cùng protein ở tỉ lệ cân bằng **1:1** và chia ngẫu nhiên. Nhóm mô hình xử lý peptide không cần allele (như MHCrank và thành phần AP của MHCflurry 2.0) có dùng flank 5 aa nhưng lại chỉ mô hình hoá bước xử lý có điều kiện trên các peptide ái lực gắn dự đoán cao (top 2%), không phản ánh toàn bộ quá trình trình diện. Đáng chú ý, phân tích của Zanzotto và cộng sự (npj Systems Biology and Applications, 2026) chỉ ra rằng các mô hình chỉ nhận peptide có thể đạt điểm rất cao (AUROC > 0,94) ngay cả khi bỏ hoặc xáo trộn thông tin allele, nhưng phần lớn mức điểm đó xuất phát từ trùng lặp peptide và artifact dữ liệu.

Mặt khác, vai trò của các **mô hình ngôn ngữ protein (PLM)** trong bài toán trình diện HLA-I vẫn còn chưa nhất quán. Một câu hỏi kỹ thuật trung tâm cần được kiểm chứng có kiểm soát là: _liệu PLM đóng băng có thực sự vượt mã hoá one-hot khi đặt trong giao thức đánh giá chặt chẽ, và sự khác biệt nằm ở việc nhúng peptide trần 8–11 aa hay nhúng toàn bộ chuỗi protein nguồn?_

Để giải quyết đồng thời khoảng trống dữ liệu–đánh giá và câu hỏi về biểu diễn PLM, chúng tôi trình bày `HLA-AF811` và `ProtFE-GAT` với ba đóng góp chính:

1. **Bộ dữ liệu và giao thức đánh giá allele-free chặt chẽ (`HLA-AF811`):** Tập trung hoàn toàn vào ligand khối phổ người (8–11-mer), tách cụm tương đồng protein nguồn bằng MMseqs2 (30%/50%), tách mốc thời gian (cuối 2023 cho `dev`), bổ sung các loại decoy (N1, N2, và N3 tuỳ chọn) khử trùng và khử lồng nhau kèm vùng flank 5 aa đối xứng, cùng tập kiểm tra ngoài từ PRIDE gồm `ext_novel` và `ext_known`.
2. **Kiến trúc `ProtFE-GAT` (ESM-C 600M ngữ cảnh protein nguồn + EGAT với flank làm cạnh):** Mô hình hoá trực tiếp peptide độ dài biến thiên (8–11 aa) bằng mã vị trí kép (N- và C-terminal), hợp nhất có cổng biểu diễn ESM-C 600M đóng băng trích xuất trên toàn bộ chuỗi protein nguồn, và đưa vùng flank 5 aa trực tiếp vào cạnh đồ thị của mạng Edge-Aware GATv2 (`EGATLayer`).
3. **Đánh giá thực nghiệm theo năm nhóm** gồm đối chiếu với các công cụ đã công bố, ablation từ one-hot + LR đến các cách tích hợp flank, so sánh sáu PLM, so sánh classifier và kiểm tra độ bền khi đổi loại decoy giữa train và test, trộn decoy, phân tầng theo độ dài và thay đổi tỷ lệ dương:âm.

![Hình 2 — Pipeline tổng quan HLA-AF811 và ProtFE-GAT](figures/workflow_protfegat.svg)

**\*Hình 2.** Sơ đồ tổng quan nghiên cứu: (A) thu thập dữ liệu (IEDB, UniProt Swiss-Prot kèm flank 5 aa, PRIDE >2024), tách tập chống rò rỉ theo cụm protein (MMseqs2) và cặp peptide dương–decoy cùng độ dài (N1 cùng protein nguồn, N2 khác protein nguồn, N3 xáo trộn cho phân tích phụ); (B) trích xuất đặc trưng: ESM-C 600M đóng băng trên toàn chuỗi protein nguồn → PCA 128 chiều, embedding acid amin học được + mã vị trí kép, hợp nhất có cổng; (C) phân loại bằng EGAT với flank 5 aa đưa vào cạnh đồ thị; (D) đánh giá bằng AUPRC kèm mức tham chiếu ngẫu nhiên, AUROC, MCC, F1, recall và rec90. Hai đường cong là hình minh họa.\*

---

## 2. Phương pháp (Methods)

### 2.1. Xây dựng bộ dữ liệu `HLA-AF811`

#### Phát biểu bài toán

Bài toán được phát biểu dưới dạng phân loại nhị phân mức peptide: cho một peptide tuyến tính độ dài $L \in \{8, 9, 10, 11\}$ (kèm vùng flank 5 aa đầu N/C và chỉ số vị trí trên protein nguồn khi bật ngữ cảnh `#ctx`), dự đoán xác suất peptide đó được trình diện tự nhiên bởi phức hợp HLA lớp I ở người mà **không truyền thông tin allele HLA** (`allele = "ANY"`).

#### Thu thập dữ liệu dương nội bộ (IEDB + UniProt)

- **Nguồn IEDB:** Bản xuất IEDB MHC ligand (tải ngày 07/12/2026) gồm **6.460.483** bản ghi. Chúng tôi lọc tuần tự: peptide tuyến tính (6.459.712), MHC lớp I (4.452.603), độ dài 8–11 aa (3.716.415), chỉ chứa 20 acid amin chuẩn (3.716.380), và chỉ giữ thí nghiệm khối phổ (3.494.534, loại bỏ dữ liệu ái lực gắn _in vitro_). Sau đó chỉ giữ bản ghi ở người (`allele` bắt đầu bằng `HLA`) có kết quả dương ở mức **tier ≤ 1** (ligand rửa trực tiếp từ tế bào sống), và gộp về một dòng duy nhất cho mỗi peptide (lấy ngày công bố sớm nhất `first_date`, hợp toàn bộ PMID).
- **Ánh xạ proteome tham chiếu:** Mọi peptide được khớp chuỗi con chính xác trên proteome tham chiếu người UniProt Swiss-Prot (`UP000005640`, `reviewed:true`) để gán protein nguồn và trích xuất **5 aa flank đầu N (`n_flank`) và 5 aa flank đầu C (`c_flank`)**. Các peptide không khớp hoặc khớp quá 5 protein (`MAX_PROTEINS_PER_PEPTIDE = 5`) bị loại bỏ. Kết quả thu được **576.822 / 732.271** peptide dương (~79%) phân bố trên **18.516** protein.
- **Lọc mốc thời gian:** Sử dụng mốc `T = 2023-12-31` và ngưỡng trễ nhập liệu `E = ngày tải − 6 tháng` (`first_date <= E`). Tập `train` và `val` (`dev`) chỉ chứa peptide có `first_date <= T`; tập `test` gồm các protein chưa từng thấy (37.514 dương, bao gồm cả bản ghi cũ và sau năm 2023).

#### Tập kiểm tra ngoài từ PRIDE

Tập `ext_test` sử dụng các bảng định danh peptide từ những dự án PRIDE công bố từ năm 2024. Các bảng PEAKS và FragPipe được chuẩn hóa theo cùng quy tắc lọc về độ dài, ký tự acid amin, bản ghi decoy và biến đổi sau dịch mã. Sau khi ánh xạ peptide lên proteome người và loại peptide trùng với tập nội bộ hoặc thuộc protein nguồn của tập phát triển, chúng tôi tách `ext_test` theo sự hiện diện trong bản chụp IEDB người dùng để xây dựng benchmark.

- `ext_novel` gồm 25.422 peptide dương chưa xuất hiện trong bản chụp IEDB.
- `ext_known` gồm 20.000 peptide dương đã xuất hiện trong bản chụp IEDB, được lấy mẫu từ phần đủ điều kiện của PRIDE.

Hai tập con hợp lại thành `ext_test`. Phụ lục báo riêng `ext_novel` tổng hợp và theo mã dự án PRIDE. Decoy kế thừa mã dự án của peptide dương đối chiếu. Một peptide có thể thuộc nhiều dự án.

#### Chia tập chống rò rỉ theo cụm protein

Để ngăn rò rỉ qua isoform, paralog hoặc chuỗi peptide chung:

1. Hợp nhất (union-find) mọi cặp protein chia sẻ ít nhất một peptide dương.
2. Gom cụm chuỗi bằng **MMseqs2** ở ngưỡng **30% độ tương đồng** và **50% độ phủ**.
3. Chỉ giữ protein có ≥ 10 ligand dương và loại cụm quá lớn (> 25% kích thước tập nhỏ nhất, tức > 100 protein/cụm).
4. Phân bổ nguyên cụm theo băm xác định (seed 20260101), với số protein dương mục tiêu là 3.000 ở train, 400 ở val và 800 ở test. Khi chuyển pool v3 thành các tập AF811, chúng tôi loại các decoy gây giao thoa về protein nguồn hoặc chuỗi peptide giữa các phân vùng. Kiểm định trên các cohort đã lưu xác nhận các tập train, val và phần giữ lại không chia sẻ accession protein nguồn. Phần giữ lại gồm test nội bộ và tập ngoài.

#### Thiết kế decoy và lấy mẫu

Mỗi decoy có cùng độ dài với peptide dương đối chiếu. Các ứng viên trùng hoặc lồng nhau với ligand dương đã biết bị lọc trong quá trình dựng pool.

- **N1 (cùng protein nguồn).** Decoy là một cửa sổ tự nhiên từ đúng accession protein được gán cho peptide dương. Thiết kế này kiểm soát tín hiệu nhận diện protein nguồn.
- **N2 (khác protein nguồn).** Decoy là một cửa sổ tự nhiên từ protein có accession khác với protein được gán cho peptide dương, lấy trong pool đủ điều kiện của cùng phân vùng.
- **N3 (xáo trộn).** Decoy được hoán vị từ peptide dương, bảo toàn thành phần acid amin. N3 chỉ được dùng trong phân tích phụ với One-hot + EGAT không ngữ cảnh protein và không flank.

Với N1 và N2, cả dương và âm đều lấy tối đa 5 residue ở mỗi phía từ chính vị trí trong protein nguồn. Ký hiệu N1/N2 ở đây theo quy ước AF811. Khi chuyển pool v3, pipeline ánh xạ lại hai nhãn và lọc các hàng có quan hệ protein không phù hợp với định nghĩa mới.

Train có tỷ lệ dương:âm **1:5**, với một tập dương chung cho N1 và N2 ở mỗi seed huấn luyện. Val, test và ext_test có tỷ lệ **1:10**, được lấy mẫu không hoàn lại từ pool nguồn theo protein với seed cố định **20260101**. Khi một loại decoy thiếu ứng viên sau lọc, chúng tôi lấy mẫu lại tập dương chung theo protein để bảo đảm tỷ lệ của cả hai loại. Hai tập con của ext_test được lấy mẫu riêng trước khi hợp nhất. Phân tích độ nhạy ở 1:20 dùng pool nguồn và áp dụng cùng nguyên tắc giới hạn tập dương. Tập cân bằng 1:1 giữ dương và lấy âm từ cohort 1:10.

#### Quy mô các tập đánh giá

**Bảng 1.** Số hàng trong các tập HLA-AF811 dùng cho mỗi điều kiện N1 hoặc N2. Hàng train minh họa seed 1.

| Tập           |  Dương |   Decoy | Dương:âm |
| ------------- | -----: | ------: | -------: |
| `train`       | 94.092 | 470.460 |      1:5 |
| `val`         | 11.139 | 111.390 |     1:10 |
| `test`        | 37.514 | 375.140 |     1:10 |
| `ext_test`    | 45.422 | 454.220 |     1:10 |
| ↳ `ext_novel` | 25.422 | 254.220 |     1:10 |
| ↳ `ext_known` | 20.000 | 200.000 |     1:10 |

### 2.2. Kiến trúc mô hình đề xuất `ProtFE-GAT`

Mô hình `ProtFE-GAT` (`egat!free#ctx~eflank=1`) kết hợp biểu diễn **ESM-C 600M ngữ cảnh protein nguồn** với mạng **Edge-Aware GATv2 (EGAT)** (mã nguồn `src/hla/gine.py`):

1. **Biểu diễn đồ thị độ dài biến thiên & mã vị trí kép:** Mỗi peptide độ dài $L \in \{8, 9, 10, 11\}$ được chuyển thành đồ thị gồm $L$ nút lõi liên kết từng cặp và một nút toàn cục (global) kết nối với các nút lõi mang embedding độ dài `glen(L)`. Mỗi nút lõi $i$ nhận tổng của embedding acid amin học được và **mã vị trí kép**: chỉ số từ đầu N ($i$) và chỉ số từ đầu C ($L - 1 - i$), giữ cố định toạ độ của hai neo sinh học chính P2 và P$\Omega$ khi độ dài thay đổi. Các cạnh $(i, j)$ mang chỉ số loại cặp nút nguồn–đích kết hợp hiệu vị trí tương đối có dấu trong chuỗi protein (kẹp trong $[-16, 16]$).
2. **Ngữ cảnh protein nguồn (`#ctx`) với ESM-C 600M:** Thay vì nhúng đoạn peptide trần 8–11 aa, mô hình **ESM-C 600M đóng băng** được chạy trên **toàn bộ chuỗi protein nguồn**, sau đó giảm chiều bằng PCA xuống $d_{\text{ctx}} = 128$. Vector của từng vị trí lõi và 5 aa flank hai đầu được cắt theo toạ độ residue, chiếu qua `LayerNorm + Linear` về chiều $d_m = 64$, và hợp nhất với embedding học được qua cổng dư:
   $$h_i \leftarrow h_i + \sigma\big(W_g [h_i ; p_i]\big) \odot p_i$$
3. **Mã hoá vùng flank 5 aa vào cạnh đồ thị (`eflank=1`):** Các residue flank đầu N và đầu C được lấy trung bình có mặt nạ thành hai vector $f_N, f_C$, sau đó đưa trực tiếp vào cạnh $(i, j)$ qua hai cổng phụ thuộc loại cạnh/khoảng cách:
   $$e^{\text{flank}}_{ij} = \sigma\big(g_N(\text{eidx}_{ij})\big) \odot f_N + \sigma\big(g_C(\text{eidx}_{ij})\big) \odot f_C$$
   Hai bảng embedding cổng $g_N, g_C$ được khởi tạo tại `-2.0` ($\sigma(-2.0) \approx 0,12$) để flank không át tín hiệu motif lõi ở đầu quá trình huấn luyện.
4. **Lớp chú ý đồ thị nhận biết cạnh (`EGATLayer`) và đầu đọc neo:** Đặc trưng cạnh $e_{ij} = e^{\text{key}}_{ij} + e^{\text{flank}}_{ij}$ và $e^v_{ij} = e^{\text{val}}_{ij} + e^{\text{flank}}_{ij}$ đi vào **cả điểm attention lẫn giá trị thông điệp**:
   $$s_{ij} = \text{LeakyReLU}\big(W_d h_i + W_s h_j + e_{ij}\big), \qquad \alpha_{ij} = \text{softmax}_j\big(a^\top s_{ij}\big)$$
   $$h_i' = \text{LN}\Big(h_i + \sum_j \alpha_{ij}\big(W_s h_j + e^v_{ij}\big)\Big), \qquad h_i'' = \text{LN}\big(h_i' + \text{FFN}(h_i')\big)$$
   Sau 3 lớp EGAT (`dmodel = 64`, `heads = 4`, `dropout = 0.1`, `ffn_mult = 2`), đầu ra ghép nối bốn đại lượng `[h_global ; mean(h_core) ; h_P2 ; h_PΩ]` qua MLP 2 lớp (`hid = 128`, `dropout = 0.2`) để xuất logit trình diện.

PCA được khớp trên residue thuộc protein nguồn của peptide dương trong tập train rồi áp dụng cố định cho các tập còn lại. Trong ablation PLM k-mer, peptide được cắt trước khi đưa qua PLM và PCA được khớp trên peptide dương của train.

### 2.3. Thiết lập thí nghiệm và chỉ số đánh giá

#### So sánh mô hình và phân tích độ bền

1. **So sánh với baseline.** Khối zero-shot gồm TransHLA-I, MHCflurry 2.0 AP, MHCflurry 2.0 A12 và NetMHCpan 4.1b. Các thiết lập A12 dùng cùng panel 12 allele và lấy điểm lớn nhất trên panel, với `Score_EL` cho NetMHCpan. Khối huấn luyện lại gồm TransHLA-I, MHCrank và MHCflurry AP trên train của HLA-AF811. ProtFE-GAT là mô hình đề xuất. So sánh chính dùng N1 trên `test` và `ext_test`, với bảng N2 rút gọn.
2. **Ablation.** Các biến thể gồm One-hot + LR, One-hot + EGAT, PLM protein + LR (linear probe), PLM k-mer 8–11 + EGAT và PLM protein + EGAT với ba cách xử lý flank. Ba biến thể cuối lần lượt bỏ flank, đưa flank vào nút và đưa flank vào cạnh. N1 là phân tích chính, với bảng N2 rút gọn.
3. **So sánh PLM.** Trên N1, giữ cố định EGAT và flank cạnh, thay PLM giữa ESM-C 600M, ESM-2 650M, ProtBert, ProtT5-XL-enc, Ankh-base và AMPLIFY-350M.
4. **So sánh bộ phân loại.** Trên N1, giữ cùng biểu diễn protein nguồn ESM-C 600M. Nhóm cổ điển gồm RF, SVM tuyến tính và LightGBM. Nhóm chuỗi gồm CNN, BiLSTM, ConvNeXt1D và Transformer Encoder. Nhóm đồ thị gồm Graph Transformer, GAT, GATv2 và EGAT.
5. **Độ bền.** Thiết kế chéo gồm bốn tổ hợp train N1/N2 × test N1/N2 với ProtFE-GAT để kiểm tra mức độ phụ thuộc vào tín hiệu protein nguồn. Một mô hình khác trộn N1 và N2 với số âm xấp xỉ bằng nhau và tỷ lệ dương:âm tổng là 1:5. Phân tích N3 dùng One-hot + EGAT không ngữ cảnh và không flank trong ma trận train/test N1, N2 và N3. Chỉ số cũng được tính riêng cho 8-, 9-, 10- và 11-mer. So sánh baseline được lặp lại ở 1:20 và 1:1, trong đó 1:1 giúp đối chiếu với tỷ lệ của TransHLA-I gốc.

#### Chọn checkpoint, ngưỡng và seed

Chọn checkpoint theo AUPRC cao nhất trên val 1:10, ưu tiên epoch sớm hơn khi bằng điểm. Ngưỡng phân loại tối đa hóa F1 trên cùng tập val và ưu tiên ngưỡng cao hơn khi bằng điểm. Với zero-shot, chỉ chọn ngưỡng trên val 1:10. Mô hình train tách dùng val theo loại decoy train, mô hình train trộn dùng val trộn, và zero-shot dùng val cùng loại decoy với tập chấm. Checkpoint và ngưỡng được giữ cố định cho tập test, tập ngoài, từng phân nhóm và từng tỷ lệ đánh giá. Ngân sách 10 epoch dành cho lượt kiểm tra sơ bộ trước khi chốt ngân sách huấn luyện.

Baseline huấn luyện lại, ablation và đánh giá decoy chéo dùng seed 1–5. Các nhóm còn lại dùng seed 1–3. Mỗi seed chạy qua tất cả nhóm được chỉ định cho seed đó. Kết quả zero-shot được tính một lần.

#### Chỉ số và độ bất định

Hai chỉ số chính là AUPRC và AUROC. AUPRC đi kèm tỷ lệ dương của cohort làm mức tham chiếu ngẫu nhiên. MCC, F1 và recall được báo tại ngưỡng đã chọn trên val. `rec90` là recall lớn nhất tại các điểm trên đường precision–recall của tập đánh giá có precision ít nhất 90%. Khoảng tin cậy 95% cho AUPRC, AUROC và rec90 theo từng seed được ước lượng bằng 200 lượt bootstrap theo cụm accession protein nguồn. Các bảng tổng hợp báo trung bình và độ lệch chuẩn giữa các seed.

## 3. Kết quả (Results)

## 4. Thảo luận (Discussion)

### 4.1. Diễn giải các phép đối chiếu

Ablation peptide trần và protein toàn chuỗi kiểm tra vai trò của ngữ cảnh khi giữ kiến trúc EGAT cố định. So sánh flank dạng nút và dạng cạnh kiểm tra hai cách đưa thông tin lân cận vào đồ thị với cùng nguồn embedding. Phép đánh giá decoy chéo kiểm tra mức độ ổn định của mô hình khi quy tắc chọn âm thay đổi. Báo riêng `ext_novel` theo dự án PRIDE giúp xem xét độ nhạy với nguồn và quy trình định danh dữ liệu ngoài.

### 4.2. Hạn chế (Limitations)

1. **Nhãn âm suy diễn.** Một số decoy có thể được trình diện trong điều kiện sinh học khác hoặc chưa được phát hiện bởi khối phổ.
2. **Nguồn protein đại diện và lấy mẫu.** Quy ước N1/N2 dựa trên accession được gán cho từng peptide. Với peptide ánh xạ được lên nhiều protein, accession đại diện giới hạn cách diễn giải quan hệ cùng hoặc khác nguồn. Tập 1:20 có thể dùng ít dương hơn tập 1:10 vì số decoy khả dụng sau lọc hữu hạn.
3. **Dữ liệu ngoài và chồng lấp với dữ liệu công bố.** Các bảng PRIDE kế thừa ngưỡng định danh của tác giả. Cờ `ext_known` mô tả sự hiện diện trong bản chụp IEDB và không xác định được toàn bộ dữ liệu huấn luyện của các công cụ zero-shot.
4. **Phạm vi allele-free.** Đầu ra mô tả khả năng trình diện chung ở người, với độ phân giải giới hạn khi cần dự đoán theo kiểu gen HLA cụ thể.

---

## 5. Kết luận (Conclusion)

HLA-AF811 cung cấp các tập đánh giá trình diện HLA-I không phụ thuộc allele cho peptide 8–11 acid amin, với phân chia theo protein nguồn, decoy có quan hệ nguồn được định nghĩa rõ và tập kiểm tra ngoài từ PRIDE. ProtFE-GAT là kiến trúc được đề xuất để kiểm tra vai trò của ngữ cảnh protein nguồn và biểu diễn flank trên cạnh trong giao thức này.

---

## Khả năng truy cập dữ liệu và mã nguồn (Data and Code Availability)

- **Mã nguồn:** `[TBD: công khai repo GitHub và gắn DOI/release khi nộp bài]`.
- **Bộ dữ liệu `HLA-AF811`:** Pipeline tái tạo dữ liệu từ IEDB, UniProt Swiss-Prot (`UP000005640`) và các dự án PRIDE công khai nằm tại `scripts/data_pipeline/`. Các cohort đã lấy mẫu được lưu dưới dạng chỉ số hàng kèm manifest và mã băm của parquet nguồn. Bản dữ liệu xử lý dự kiến lưu trữ tại `[TBD: Zenodo DOI]` sau khi kiểm tra điều khoản phân phối lại.

---

## Danh mục hình minh hoạ dự kiến

- ✅ `Hình 1` — Con đường xử lý và trình diện kháng nguyên HLA-I (`figures/hla_i_antigen_presentation.svg`).
- ✅ `Hình 2` — Pipeline tổng quan `HLA-AF811` và kiến trúc `ProtFE-GAT` (`figures/workflow_protfegat.svg`).
- `[Figure TBD: Hình 3]` — Comparison: so sánh `ProtFE-GAT` với TransHLA-I, MHCflurry 2.0 (AP/A12) và NetMHCpan `[TBD]`.
- `[Figure TBD: Hình 4]` — Ablation trên ESM-C 600M + EGAT (từ one-hot + LR đến flank làm cạnh).
- `[Figure TBD: Hình 5]` — PLM Comparison: so sánh 6 PLM trên `ProtFE-GAT`.
- `[Figure TBD: Hình 6]` — Classifier Comparison: so sánh 11 bộ phân loại (cổ điển, chuỗi, đồ thị).
- `[Figure TBD: Hình 7]` — Robustness: train trộn N1+N2 vs train tách và breakdown 8/9/10/11-mer.

---

## Tài liệu tham khảo chính (đã xác nhận từ `docs/related_work.md`)

1. **TransHLA-I** (2025). _GigaScience_. DOI: `10.1093/gigascience/giaf008` (PMID: 40036690).
2. **MHCrank** (2022). _Cell Reports Methods_. DOI: `10.1016/j.crmeth.2022.100293` (PMID: 36160050).
3. **MHCflurry 2.0** (O'Donnell et al., 2020). _Cell Systems_. DOI: `10.1016/j.cels.2020.06.010` (PMID: 32711842).
4. **Zanzotto et al.** (2026). _npj Systems Biology and Applications_. DOI: `10.1038/s41540-026-00776-2` (PMID: 42481507).
5. **NetMHCpan-4.1** (Reynisson et al., 2020). _Nucleic Acids Research_. DOI: `10.1093/nar/gkaa379` (PMID: 32406916).
6. **HLAthena** (Sarkizova et al., 2020). _Nature Biotechnology_. DOI: `10.1038/s41587-019-0322-9` (PMID: 31844290).
7. **BigMHC** (Albert et al., 2023). _Nature Machine Intelligence_. DOI: `10.1038/s42256-023-00694-6` (PMID: 37829001).
8. **MixMHCpred 3.0** (2025). _Genome Medicine_. DOI: `10.1186/s13073-025-01450-8` (PMID: 40114147).
9. **MUNIS** (2025). _Nature Machine Intelligence_. DOI: `10.1038/s42256-024-00971-y` (PMID: 40008296).
10. **HLApollo** (2024). _Nature Communications_. DOI: `10.1038/s41467-024-54887-7` (PMID: 39737928).
11. **Hashemi et al.** (2023). _Frontiers in Bioinformatics_. DOI: `10.3389/fbinf.2023.1207380` (PMID: 37663788).
12. **IEDB 2024** (2025). _Nucleic Acids Research_. DOI: `10.1093/nar/gkae1092` (PMID: 39558162).
