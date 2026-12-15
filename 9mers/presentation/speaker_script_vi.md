# Kịch bản thuyết trình (bản tiếng Việt): dự đoán trình diện 9-mer HLA-I

Đây là bản dịch để **hiểu và luyện tập**. Bài nói thật bằng tiếng Anh (file `speaker_script.md`), cùng 35 slide, cùng tổng 20 phút. Số liệu là số in trên slide (trung bình 3 seed, protein giữ lại, decoy N2, AUPRC ngẫu nhiên 0,048). Thuật ngữ tiếng Anh trên slide được giữ nguyên.

## Kế hoạch thời gian

| Slide | Nội dung | Thời gian | Tích lũy |
|---|---|---|---|
| 1 | Mở đầu | 0:33 | 0:33 |
| 2 | Dàn bài | 0:15 | 0:48 |
| 3 | Phần 1 (slide chuyển phần) | 0:05 | 0:53 |
| 4 | Trình diện kháng nguyên HLA lớp I | 0:50 | 1:43 |
| 5 | Anchor và tính đa hình | 0:45 | 2:28 |
| 6 | Vì sao dự đoán trình diện quan trọng | 0:25 | 2:53 |
| 7 | Bốn khoảng trống của các công cụ hiện có | 0:45 | 3:38 |
| 8 | Khung làm việc đề xuất | 0:35 | 4:13 |
| 9 | Phần 2 (slide chuyển phần) | 0:05 | 4:18 |
| 10 | Dữ liệu thu thập từ nguồn | 0:35 | 4:53 |
| 11 | Chia theo protein nguồn | 0:50 | 5:43 |
| 12 | Negative là decoy, chọn theo ba cách | 0:50 | 6:33 |
| 13 | Kiến trúc: ESM C + GATv2 | 1:00 | 7:33 |
| 14 | Các chỉ số đánh giá | 0:40 | 8:13 |
| 15 | Tổng quan các thí nghiệm | 0:20 | 8:33 |
| 16 | Phần 3 (slide chuyển phần) | 0:10 | 8:43 |
| 17 | A - Ablation (cắt bỏ từng thành phần) | 1:00 | 9:43 |
| 18 | B - Biểu diễn, allele-free | 0:20 | 10:03 |
| 19 | B - Biểu diễn, allele-reliant | 0:50 | 10:53 |
| 20 | C - Bộ phân loại, allele-free | 0:20 | 11:13 |
| 21 | C - Bộ phân loại, allele-reliant | 0:40 | 11:53 |
| 22 | D - Định nghĩa decoy | 0:45 | 12:38 |
| 23 | E - Mã hóa allele | 0:50 | 13:28 |
| 24 | F - Dữ liệu sau mốc thời gian | 0:35 | 14:03 |
| 25 | G - Tìm lại anchor | 0:45 | 14:48 |
| 26 | H - Rò rỉ theo nghiên cứu | 0:35 | 15:23 |
| 27 | L - Bỏ từng allele (leave-one-allele-out) | 0:45 | 16:08 |
| 28 | T - Độ sâu và số head | 0:20 | 16:28 |
| 29 | T - Độ rộng và cửa sổ | 0:20 | 16:48 |
| 30 | T - Dropout và độ rộng head | 0:12 | 17:00 |
| 31 | T - Tối ưu hóa | 0:20 | 17:20 |
| 32 | Phần 4 (slide chuyển phần) | 0:05 | 17:25 |
| 33 | Vì sao PLM đóng băng không giúp 9-mer | 1:00 | 18:25 |
| 34 | Hạn chế | 0:35 | 19:00 |
| 35 | Kết luận và bước tiếp theo | 1:00 | 20:00 |

Các phần: giới thiệu slide 1-8 (4:13), phương pháp 9-15 (4:20), kết quả 16-31 (8:47), thảo luận 32-35 (2:40). Mốc kiểm tra (thời điểm khi nói xong slide): slide 8 lúc 4:13, slide 15 lúc 8:33, slide 19 lúc 10:53, slide 27 lúc 16:08, slide 31 lúc 17:20. Nếu đến slide 27 mà trễ hơn 1 phút, rút bốn slide T (28 đến 31) còn một câu.

## Từng slide

### Slide 1 - Mở đầu  (0:33)

*Trên màn hình / chỉ vào:* Slide tiêu đề.

Xin chào mọi người. Tên tôi là Cao Tiến Anh. Đề tài của tôi là dự đoán một peptide 9 acid amin có được trình diện tự nhiên bởi phân tử HLA lớp I hay không. Câu hỏi chính rất đơn giản: mô hình ngôn ngữ protein có thực sự giúp ích không? Tôi so sánh bộ mã hóa ESM C đóng băng đưa vào mạng graph attention GATv2 với đầu vào one-hot thông thường. Và tôi tự xây toàn bộ dataset từ nguồn gốc, không dùng dataset đóng gói sẵn của bài báo nào.

### Slide 2 - Dàn bài  (0:15)

*Trên màn hình / chỉ vào:* Bốn phần trên màn hình.

Bài nói có bốn phần. Một, vấn đề và bốn khoảng trống của các công cụ hiện có. Hai, dữ liệu và các mô hình. Ba, chín thí nghiệm cộng một phép quét siêu tham số. Bốn, thảo luận, hạn chế và kết luận.

### Slide 3 - Phần 1 (slide chuyển phần)  (0:05)

*Trên màn hình / chỉ vào:* Slide chuyển phần: không dừng lâu.

Tôi bắt đầu với phần sinh học và bài toán.

### Slide 4 - Trình diện kháng nguyên HLA lớp I  (0:50)

*Trên màn hình / chỉ vào:* Hoạt họa: cùng một peptide vừa rãnh này, không vừa rãnh kia.

Bài toán luôn xoay quanh một cặp: một peptide và một allele. Mỗi allele HLA lớp I có một rãnh với các túi (pocket) giữ các gốc neo (anchor) của peptide. Với HLA-A*02:01, các anchor ở vị trí 2 và 9. Cùng peptide GILGFVFTL vừa với rãnh của A*02:01 nên có xác suất cao, nhưng không vừa các túi của C*05:01, nên câu trả lời thay đổi theo allele. Một decoy có anchor không phù hợp thì không vừa cả hai. Nhãn lấy từ khối phổ: một ligand được tách ra từ bề mặt tế bào đã vượt qua proteasome và TAP, nên các bước đó đã nằm sẵn trong nhãn. Các xác suất trên hình chỉ để minh họa.

### Slide 5 - Anchor và tính đa hình  (0:45)

*Trên màn hình / chỉ vào:* Trái: anchor P2 và P9. Phải: bốn allele luân phiên.

Hai sự thật về rãnh quyết định cả mô hình. Thứ nhất, các anchor: túi B dưới vị trí 2 và túi F dưới vị trí 9 quyết định phần lớn khả năng gắn, còn phần giữa peptide phình ra hướng về thụ thể tế bào T. Vì vậy, một mô hình thực sự học được sự trình diện nên tự tìm ra P2 và P9. Đó là thí nghiệm G. Thứ hai, tính đa hình: mỗi allele có các gốc khác nhau ở các túi nên ưa anchor khác nhau, và HLA-C*05:01 còn dời anchor đầu sang vị trí 3. Do đó mô hình phải biết nó đang xem allele nào. Đó là thí nghiệm E và L.

### Slide 6 - Vì sao dự đoán trình diện quan trọng  (0:25)

*Trên màn hình / chỉ vào:* Ba biểu tượng ứng dụng.

Vì sao điều này quan trọng? Ba ứng dụng. Vaccine ung thư cá thể hóa, vì tế bào T chỉ thấy peptide của khối u nếu nó được trình diện. Vaccine bệnh truyền nhiễm, nơi ta muốn các epitope thực sự được trình diện. Và bệnh tự miễn, với B*27:05 là ví dụ kinh điển. Ở cả ba, chỉ riêng ái lực gắn là chưa đủ.

### Slide 7 - Bốn khoảng trống của các công cụ hiện có  (0:45)

*Trên màn hình / chỉ vào:* Bốn khoảng trống được đánh số, hình rò rỉ ở dưới.

Các công cụ hiện có rất mạnh, nhưng bốn điểm vẫn chưa rõ, và mỗi điểm trở thành một thí nghiệm. Một: mỗi bài báo định nghĩa negative khác nhau nên điểm số không so sánh được. Hai: rò rỉ dữ liệu. Hai peptide 9 acid amin từ cùng một protein có thể giống nhau tới tám trên chín gốc, nên nếu chia theo peptide thì mô hình gần như đã thấy peptide kiểm tra. Ba: ít được kiểm tra trên allele chưa thấy hoặc dữ liệu mới. Bốn: chưa rõ mô hình ngôn ngữ protein có giúp cho 9-mer không, vì chúng được huấn luyện trên protein đầy đủ.

### Slide 8 - Khung làm việc đề xuất  (0:35)

*Trên màn hình / chỉ vào:* Hình khung bốn giai đoạn.

Đây là toàn bộ khung làm việc trong một hình. Giai đoạn một là thu thập dữ liệu từ IEDB và UniProt, chia theo protein và tạo decoy. Giai đoạn hai là bộ mã hóa ESM C đóng băng, chiếu xuống 64 chiều và thêm embedding vị trí. Giai đoạn ba là ba lớp GATv2 trên đồ thị các nút peptide. Giai đoạn bốn là một MLP cho ra xác suất trình diện. Tôi sẽ đi qua từng phần ngay sau đây.

### Slide 9 - Phần 2 (slide chuyển phần)  (0:05)

*Trên màn hình / chỉ vào:* Slide chuyển phần.

Phần hai: vật liệu và phương pháp.

### Slide 10 - Dữ liệu thu thập từ nguồn  (0:35)

*Trên màn hình / chỉ vào:* Bảng các bước lọc; đọc dòng cuối.

Mọi thứ được tải từ IEDB và UniProt và do tôi tự xử lý. Mỗi bước lọc đều ghi lại số hàng, nên có thể dựng lại chính xác dataset. Ban đầu là 6,46 triệu hàng. Loại MHC lớp II là lần cắt lớn nhất, và các mẫu dương chỉ dùng dữ liệu khối phổ. Còn lại 1,32 triệu cặp peptide-allele duy nhất. Giới hạn ở 9-mer và 37 allele cho 20.439 mẫu dương từ 125 nghiên cứu. Với hai mươi decoy cho mỗi một trong ba loại trên mỗi mẫu dương, bảng cuối có 1.227.194 hàng.

### Slide 11 - Chia theo protein nguồn  (0:50)

*Trên màn hình / chỉ vào:* Bốn bước bên trái, bảng các tập đánh giá bên phải.

Đây là điểm khác chính so với các công trình trước: đơn vị chia là protein nguồn, không phải peptide. Tôi ánh xạ mỗi mẫu dương về protein của nó bằng khớp chính xác, gộp các protein chia sẻ peptide bằng union-find, gom cụm bằng MMseqs2 ở 30% tương đồng, rồi chia theo cụm. Nhóm lớn hơn một phần tư pool bị loại. Kết quả là ba tập kiểm tra: protein giữ lại, 4.154 mẫu dương; ba allele chưa từng thấy khi huấn luyện, 577 mẫu dương; và một tập nhỏ 245 mẫu dương từ các nghiên cứu công bố sau mốc thời gian, nơi mức ngẫu nhiên cao hơn, 0,064.

### Slide 12 - Negative là decoy, chọn theo ba cách  (0:50)

*Trên màn hình / chỉ vào:* Ba loại decoy N1, N2, N3.

Khối phổ không thể chứng minh một peptide không được trình diện, nên tôi gọi các negative là decoy. Có ba loại, mỗi loại chặn một lối tắt khác nhau. N1 là một 9-mer ngẫu nhiên từ proteome. N2 là một 9-mer khác từ cùng protein nguồn, để mô hình không thể chỉ nhận ra protein. N3 là mẫu dương với các gốc bị xáo trộn: cùng thành phần, nên chỉ vị trí mới phân biệt được. Mỗi mẫu dương có hai mươi decoy mỗi loại, nên AUPRC ngẫu nhiên là 0,048. Tôi không dùng negative của IEDB, vì gần như tất cả nằm trên một allele và gần 7.000 cặp mâu thuẫn với mẫu dương.

### Slide 13 - Kiến trúc: ESM C + GATv2  (1:00)

*Trên màn hình / chỉ vào:* Hình kiến trúc; đi theo từ trái sang phải.

Đây là mô hình chính. Peptide đi qua ESM C 600 triệu tham số, được giữ đóng băng: embedding được tính một lần và lưu đệm. Tôi bỏ token đầu và token cuối, giữ một vector 1.152 chiều cho mỗi gốc, chiếu xuống 64 chiều và thêm embedding vị trí học được. Allele được mã hóa bằng pseudosequence 34 gốc của rãnh, được làm phẳng và chiếu thành một nút phụ. Vậy đồ thị có mười nút: chín vị trí peptide nối với các láng giềng trong phạm vi hai vị trí, và một nút allele nối với tất cả. Ba lớp GATv2 truyền thông điệp, rồi chín nút peptide được làm phẳng thành 576 số và một MLP cho ra một logit. Biến thể không có allele đơn giản là bỏ nút allele, nên so sánh hai bản đo được giá trị của allele. Sau đó tôi cũng thay ESM C bằng đầu vào one-hot.

### Slide 14 - Các chỉ số đánh giá  (0:40)

*Trên màn hình / chỉ vào:* AUPRC, AUC, ma trận nhầm lẫn.

Có hai loại chỉ số. Chỉ số chính là AUPRC, diện tích dưới đường precision-recall. Nó không cần ngưỡng, và mức ngẫu nhiên là tỉ lệ mẫu dương, 0,048. AUC đo khả năng xếp hạng, mức ngẫu nhiên là 0,5. Các chỉ số còn lại cần ngưỡng, tôi đặt trên validation để đạt khoảng 90% precision, giống thực tế khi chọn vài ứng viên để tổng hợp: sensitivity, precision, accuracy và MCC. Chỉ riêng accuracy gây hiểu lầm, vì trả lời 'không' cho mọi mẫu đã được 0,952. Mọi số là trung bình trên ba seed.

### Slide 15 - Tổng quan các thí nghiệm  (0:20)

*Trên màn hình / chỉ vào:* Mười thẻ thí nghiệm A đến T.

Mười thí nghiệm tiếp theo, theo thứ tự này. A đến C so sánh đầu vào, biểu diễn và bộ phân loại. D là định nghĩa decoy. E và L xét allele. F, G và H kiểm tra dữ liệu mới hơn, vị trí anchor và chia theo cả nghiên cứu. T là phép quét siêu tham số.

### Slide 16 - Phần 3 (slide chuyển phần)  (0:10)

*Trên màn hình / chỉ vào:* Slide chuyển phần.

Phần ba: kết quả. Mọi số là trung bình ba seed, trên protein giữ lại với decoy N2. AUPRC ngẫu nhiên là 0,048.

### Slide 17 - A - Ablation (cắt bỏ từng thành phần)  (1:00)

*Trên màn hình / chỉ vào:* Hai bảng: allele-free ở trên, allele-reliant ở dưới.

Thí nghiệm A hỏi đầu vào và bộ phân loại mỗi thứ có xứng đáng không, khi có và không có allele. Thành phần acid amin không có vị trí, nên ngay cả GATv2 cũng chỉ đạt 0,17. Mô hình tuyến tính đạt 0,572 trên one-hot và trên ESM C như nhau, nên ESM C không thêm gì cho mô hình tuyến tính, và mô hình tuyến tính hoàn toàn không dùng được allele: free và reliant giống nhau. GATv2 trên ESM C tăng từ 0,590 lên 0,807 khi có allele, mức tăng 0,22. Trên one-hot là từ 0,670 lên 0,865. Vậy cần cả vị trí lẫn bộ phân loại phi tuyến, nhưng không cần ESM C: one-hot hơn nó 0,058. Trên slide này ngưỡng tối đa hóa F1, vì các mô hình yếu nhất không bao giờ đạt precision 90%.

### Slide 18 - B - Biểu diễn, allele-free  (0:20)

*Trên màn hình / chỉ vào:* Tám encoder, ẩn allele.

Thí nghiệm B, ẩn allele, nên mô hình chỉ thấy peptide. One-hot và BLOSUM62 dẫn đầu ở khoảng 0,67. ESM-2 theo sau, và ESM C thuộc nhóm thấp nhất, 0,59 đến 0,60. Mọi mô hình đều yếu ở đây, nên ý chính chỉ là không PLM nào có lợi thế.

### Slide 19 - B - Biểu diễn, allele-reliant  (0:50)

*Trên màn hình / chỉ vào:* Cùng tám encoder, nay có allele.

Khi có allele, bộ phân loại cố định là GATv2 và chỉ đổi biểu diễn. One-hot đạt 0,863 và BLOSUM62 0,864, như nhau trong phạm vi dao động giữa các seed. ESM-2 thấp hơn một chút: 0,852 ở 150 triệu tham số và 0,854 ở 650 triệu. ProtT5 là 0,832, ESM C 0,814 và 0,808, và ProtBert 0,784. Kích thước không giúp ở cả hai họ. ESM C, mô hình có trong tiêu đề, thấp hơn one-hot khoảng 0,05, và recall ở precision 90% của nó là 0,47 so với 0,63.

### Slide 20 - C - Bộ phân loại, allele-free  (0:20)

*Trên màn hình / chỉ vào:* Bảy bộ phân loại, one-hot, ẩn allele.

Thí nghiệm C khi không có allele: các bộ phân loại gần nhau. GATv2 và GAT dẫn đầu ở 0,673 và 0,671, CNN ở 0,638, và BiLSTM cuối cùng ở 0,596. Khoảng cách này nhỏ so với những gì allele mang lại.

### Slide 21 - C - Bộ phân loại, allele-reliant  (0:40)

*Trên màn hình / chỉ vào:* Cùng các bộ phân loại, có allele.

Khi có allele, graph attention dẫn đầu: GATv2 0,865 và GAT 0,861. GATv2 hơn GAT chỉ 0,004, nằm trong dao động giữa các seed, nên tôi chỉ nói là ít nhất ngang bằng, không nói là tốt hơn. CNN theo sau ở 0,826, rồi ConvNeXt và ConvNeXt V2, và mCNN cùng BiLSTM ở 0,762, thấp hơn GATv2 khoảng 0,10. mCNN thuộc nhóm yếu nhất. Accuracy chỉ chạy từ 0,967 đến 0,979, đó là lý do tôi dựa vào AUPRC.

### Slide 22 - D - Định nghĩa decoy  (0:45)

*Trên màn hình / chỉ vào:* Ma trận 3x3, nhìn cột N3.

Thí nghiệm D trả lời khoảng trống thứ nhất. Hàng là loại decoy dùng để huấn luyện, cột là loại dùng để kiểm tra. Hãy nhìn cột N3, các peptide bị xáo trộn, nơi chỉ vị trí mới phân biệt mẫu dương với decoy. Mô hình huấn luyện trên N1 hoặc N2 tụt từ khoảng 0,86 xuống 0,57 hoặc 0,58 ở đó. Vậy chỉ kiểm tra trên một loại decoy có thể thổi phồng điểm tới 0,29. Huấn luyện trên N3 bền vững nhất, nhưng mất 0,11 trên N2. Vì mỗi bài báo định nghĩa negative khác nhau, điểm giữa các công cụ không so sánh được.

### Slide 23 - E - Mã hóa allele  (0:50)

*Trên màn hình / chỉ vào:* Sáu hàng: không có, identity, pseudosequence; đã thấy và chưa thấy.

Thí nghiệm E: cùng peptide, cùng GATv2; chỉ có thứ mô hình được cho biết về allele là thay đổi. Biết allele đáng giá cộng 0,19. Trên allele đã thấy, identity và pseudosequence ngang nhau ở khoảng 0,864. Trên ba allele chưa thấy thì chúng tách ra. Pseudosequence đạt 0,547, cao hơn không có allele ở 0,478, trong khi embedding identity sụp xuống 0,324, thấp hơn cả mô hình không biết gì, vì allele mới không có embedding đã học. Pseudosequence mô tả chính cái rãnh nên nó chuyển giao được.

### Slide 24 - F - Dữ liệu sau mốc thời gian  (0:35)

*Trên màn hình / chỉ vào:* Ba mô hình, hai tập kiểm tra.

Thí nghiệm F kiểm tra các nghiên cứu công bố sau mốc thời gian. Mọi mô hình mất 0,15 đến 0,19 AUPRC và thứ hạng không đổi, nên đây là bài toán khó trên dữ liệu khác tập huấn luyện, không phải mô hình hỏng. GATv2 có allele tụt từ 0,865 xuống 0,673, vẫn cao hơn xa mức nền hồi quy logistic 0,414 và mức ngẫu nhiên 0,064. Lưu ý: chỉ có 245 mẫu dương từ năm allele.

### Slide 25 - G - Tìm lại anchor  (0:45)

*Trên màn hình / chỉ vào:* Bảng hai vị trí hàng đầu cho từng allele.

Thí nghiệm G hỏi mô hình học sinh học của sự trình diện hay chỉ học các artefact của dữ liệu. Tôi đột biến từng vị trí một và đo điểm giảm bao nhiêu. Với 21 trên 23 allele, hai vị trí quan trọng nhất là P2 và P9, ở cả ba seed. Hai ngoại lệ là HLA-C*04:01 và C*05:01, nơi P3 xếp trên P2; cả hai đều là allele HLA-C. Các vị trí anchor không có trong nhãn, trong đặc trưng hay trong hàm mất mát, vậy mà vẫn lên đầu.

### Slide 26 - H - Rò rỉ theo nghiên cứu  (0:35)

*Trên màn hình / chỉ vào:* Bảng và biểu đồ bốn cột.

Thí nghiệm H giữ lại nguyên cả nghiên cứu, vì chia theo protein vẫn có thể để cùng một phòng thí nghiệm, dòng tế bào và máy đo ở cả hai phía. Điểm giảm từ 0,865 xuống 0,693, mất 0,17, và mức ngẫu nhiên thấp hơn nhiều ở đây, 0,024. Đặt bốn bối cảnh kiểm tra cạnh nhau, điểm trải từ 0,55 đến 0,87: con số bạn công bố phụ thuộc vào cách chia bạn chọn.

### Slide 27 - L - Bỏ từng allele (leave-one-allele-out)  (0:45)

*Trên màn hình / chỉ vào:* Bảng theo nhóm allele.

Thí nghiệm L đi xa hơn E. Với mỗi một trong 23 allele, tôi bỏ nó khỏi huấn luyện và kiểm tra trên chính nó. Trung bình trên các allele, pseudosequence cho 0,681 khi chưa thấy so với 0,873 khi đã thấy, cái giá là 0,19, trong khi identity giảm từ 0,873 xuống 0,465. Các allele được nhóm theo số gốc của rãnh khác với láng giềng gần nhất. Allele twin tăng 0,15 so với không có thông tin allele, intermediate tăng 0,14, và isolated chỉ 0,03, vì không có họ hàng gần để mượn.

### Slide 28 - T - Độ sâu và số head  (0:20)

*Trên màn hình / chỉ vào:* Hai bảng nhỏ.

Thí nghiệm T, phép quét siêu tham số, mỗi lần đổi một tham số. Độ sâu gần như không quan trọng: một, hai và ba lớp bằng nhau ở khoảng 0,864, chỉ bốn lớp giảm khoảng 0,009. Bốn đến tám head bằng nhau; một hoặc hai head giảm khoảng 0,009.

### Slide 29 - T - Độ rộng và cửa sổ  (0:20)

*Trên màn hình / chỉ vào:* Hai bảng nhỏ.

Độ rộng 64 là điểm tối ưu: 32 giảm 0,008, 128 giảm 0,012, và 256 sụp xuống 0,796 với dao động giữa các seed lớn. Cửa sổ attention gần như không quan trọng. Cửa sổ 1 đã chạy được, gợi ý rằng nút allele mang phần lớn thông tin tầm xa.

### Slide 30 - T - Dropout và độ rộng head  (0:12)

*Trên màn hình / chỉ vào:* Hai bảng nhỏ.

Điều chuẩn hóa gần như không quan trọng: mọi biến thể dropout và độ rộng head đều trong vòng 0,008 so với mặc định.

### Slide 31 - T - Tối ưu hóa  (0:20)

*Trên màn hình / chỉ vào:* Learning rate và weight decay.

Tối ưu hóa: learning rate 0,001 cho AUPRC tốt nhất của phép quét, 0,8689, nhưng chỉ hơn mặc định 0,004, khoảng một độ lệch chuẩn giữa các seed, nên tôi coi là hòa. Rate 0,005 mất 0,03, và weight decay chỉ gây hại. Tôi giữ mặc định.

### Slide 32 - Phần 4 (slide chuyển phần)  (0:05)

*Trên màn hình / chỉ vào:* Slide chuyển phần.

Phần bốn: thảo luận và kết luận.

### Slide 33 - Vì sao PLM đóng băng không giúp 9-mer  (1:00)

*Trên màn hình / chỉ vào:* Ba lý do đánh số, rồi hai thẻ bên cạnh.

Vì sao PLM đóng băng không giúp cho 9-mer? Ba lý do, theo thứ tự quan trọng. Một: one-hot đã mô tả trọn vẹn một 9-mer. Chín vị trí nhân hai mươi chữ cái là toàn bộ thông tin, và PLM chỉ có thể mã hóa lại. Hai: ESM-2 và ESM C được huấn luyện trên protein đầy đủ, và chín gốc tự do nằm rất xa phân phối đó, không có ngữ cảnh để attend. Ba: mục tiêu huấn luyện không đúng. Các mô hình này học tín hiệu tiến hóa, trong khi sự trình diện là sự khớp hóa lý vào các túi B và F. Kích thước không phải lời giải thích: từ 150 lên 650 triệu không đổi gì, và ESM C ở 600 triệu không hơn ở 300 triệu. Nhưng PLM không vô dụng: mô hình tuyến tính đạt 0,572 trên ESM C so với 0,105 trên thành phần acid amin, nên nó nắm được hóa học thật.

### Slide 34 - Hạn chế  (0:35)

*Trên màn hình / chỉ vào:* Ba hạn chế đánh số.

Ba hạn chế. Một: decoy không phải negative đã được xác minh, và thí nghiệm D cho thấy lựa chọn này làm điểm thay đổi tới 0,29. Hai: kết luận của tôi chỉ nói về PLM đóng băng. MUNIS tinh chỉnh ESM-2 từ đầu đến cuối, và tôi không khẳng định gì về tinh chỉnh. Ba: các tập kiểm tra đặc biệt còn nhỏ. Tập allele chưa thấy có ba allele, và B*27:05 chiếm 292 trên 577 mẫu dương. Tập sau mốc thời gian có 245 mẫu dương và năm allele.

### Slide 35 - Kết luận và bước tiếp theo  (1:00)

*Trên màn hình / chỉ vào:* Ba thông điệp, hai bước tiếp theo.

Để kết luận, ba bài học về phương pháp, không phải một công cụ tốt hơn. Một: chia theo protein nguồn là đơn vị đúng. Hai: PLM đóng băng không giúp 9-mer, và mô hình lớn hơn cũng không giúp hơn. Trên cùng một GATv2, one-hot đạt 0,863, ESM-2 0,854 và ESM C 0,808. Ba: kiến trúc, cách mã hóa allele và thiết kế đánh giá quan trọng hơn biểu diễn. Bộ phân loại làm điểm đổi khoảng 0,10, allele 0,19, loại decoy 0,29 và cách chia tới 0,32. Tiếp theo, tôi sẽ so với NetMHCpan-4.1 và MHCflurry 2.0 trên cùng các protein kiểm tra, và mở rộng sang độ dài 8, 10 và 11. Xin cảm ơn, tôi sẵn sàng nhận câu hỏi.

## Câu hỏi dự kiến và trả lời ngắn

**H. Vì sao kết quả của ESM C là kết quả âm, và có công bằng không?**  
Công bằng trong bối cảnh này: cùng GATv2, cùng dữ liệu, cùng cách chia, bộ mã hóa đóng băng, chỉ đổi đầu vào. Tôi chỉ khẳng định PLM đóng băng không giúp 9-mer. Tinh chỉnh (như MUNIS) chưa được thử nên có thể vẫn giúp. Bằng chứng ở slide 19: one-hot 0,863, ESM-2 0,854, ESM C 0,808; kích thước không giúp ở cả hai họ.

**H. Vì sao dùng AUPRC mà không dùng accuracy?**  
Với hai mươi decoy cho mỗi mẫu dương, đoán 'không' cho mọi mẫu đã được accuracy 0,952. AUPRC có mức ngẫu nhiên rõ ràng là 0,048 và không cần ngưỡng; sensitivity, precision và MCC được báo cáo ở ngưỡng validation cho precision 90%.

**H. Vì sao slide 17 dùng ngưỡng khác với các slide còn lại?**  
Slide 17 dùng ngưỡng tối đa hóa F1 trên validation, vì các mô hình yếu nhất (thành phần acid amin) không bao giờ đạt precision 90% và sẽ để trống. AUPRC và AUC không phụ thuộc ngưỡng nên so sánh được giữa mọi slide.

**H. Negative của bạn có phải negative thật không?**  
Không. Khối phổ không chứng minh được sự vắng mặt, nên đó là decoy. Thí nghiệm D cho thấy lựa chọn này quan trọng (tới 0,29 trên decoy bị xáo trộn); tôi dùng ba loại decoy và báo N2 là tập chính.

**H. Làm sao biết cách chia không bị rò rỉ?**  
Đơn vị là cụm protein (30% tương đồng, MMseqs2), nên paralog và isoform đi cùng nhau. Thí nghiệm H đi xa hơn và giữ lại cả nghiên cứu: điểm giảm từ 0,865 xuống 0,693, đó là cái giá của việc loại hiệu ứng phòng thí nghiệm và máy đo.

**H. Vì sao mã hóa identity thất bại với allele mới?**  
Nó là một bảng tra cứu học được trên 34 allele huấn luyện; allele mới không có vector đã học (trong leave-one-allele-out dùng embedding trung bình). Pseudosequence mô tả các gốc của rãnh nên allele mới giống allele đã biết thì chuyển giao được: 0,547 so với 0,324 trên allele chưa thấy.

**H. Bạn đã so sánh với NetMHCpan hay MHCflurry chưa?**  
Chưa: đó là bước tiếp theo đầu tiên, trên cùng các protein kiểm tra. Công trình này là một so sánh có kiểm soát về đầu vào và các lựa chọn thiết kế, không tuyên bố là công cụ tốt hơn.

## Bảng thuật ngữ

- **AUPRC**: Diện tích dưới đường precision-recall; chỉ số chính; mức ngẫu nhiên = tỉ lệ mẫu dương = 0,048.
- **AUC**: Diện tích dưới đường ROC; đo khả năng xếp hạng; mức ngẫu nhiên = 0,5.
- **Sensitivity / recall**: Tỉ lệ mẫu dương được tìm ra ở ngưỡng đã chọn.
- **MCC**: Hệ số tương quan Matthews; dùng cả bốn ô của ma trận nhầm lẫn, chịu được mất cân bằng lớp.
- **allele-free / allele-reliant**: Mô hình không biết / có biết allele (pseudosequence 34 gốc của rãnh).
- **pseudosequence**: 34 gốc acid amin lót rãnh HLA, dùng để mô tả allele.
- **decoy (N1, N2, N3)**: Peptide giả làm negative: ngẫu nhiên từ proteome / cùng protein nguồn / mẫu dương bị xáo trộn.
- **anchor (P2, P9)**: Các gốc peptide cắm vào túi B và F của rãnh; quyết định phần lớn khả năng gắn.
- **frozen PLM**: Mô hình ngôn ngữ protein không được huấn luyện lại; embedding được tính một lần.
- **seed**: Lần chạy với khởi tạo ngẫu nhiên khác nhau; mọi số là trung bình ba seed.

## Kiểm tra trước khi thuyết trình

- Slide 17 (A) dùng ngưỡng F1; slide 14 và 18 đến 31 dùng ngưỡng precision 90%. Chú thích trên slide 17 đã nói; hãy nói to một lần.
- Cùng một mô hình hiện số hơi khác giữa slide 17 và 19 (one-hot + GATv2 có allele: 0,8650 và 0,8627; ESM C: 0,8069 và 0,8077) vì đến từ các lần chạy khác nhau. Nếu bị hỏi, làm tròn thành 0,86 và 0,81.
- Các slide T chỉ có phép quét allele-reliant. Phép quét allele-free đã có (tốt nhất theo validation: attention dropout 0,3, tăng 0,014 trên test) nếu có người hỏi liệu mặc định có phù hợp cho mô hình không có allele.
- Giữ các slide 3, 9, 16 và 32 trong 10 giây hoặc ít hơn; chúng chỉ là điểm chuyển phần.
