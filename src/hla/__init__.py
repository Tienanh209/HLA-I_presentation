"""hla: thí nghiệm dự đoán trình diện HLA-I 9-mer (Stage 1).

Cấu trúc:
  settings     cấu hình (một dataclass, đọc từ CFG_JSON hoặc tham số)
  data         nạp dataset, pool cache, pseudosequence, các tập train / val / test
  metrics      AUPRC, AUROC, rec@P0.9, bootstrap theo nhóm peptide
  features     biểu diễn peptide cho MLP / hồi quy (one-hot, BLOSUM, AAC+DPC, ESM)
  plm          nạp PLM, cache embedding ra đĩa
  nets         kiến trúc: cnn, mcnn, bilstm, convnext, convnextv2, gat, gatv2, hgat, hgatv2 và MLP
  models       Spec (cú pháp tên mô hình) và Session (huấn luyện, dự đoán, đánh giá)
  results      lưu kết quả, chạy lại bỏ qua dòng đã xong
  experiments  A, B, C, D, E, F, G, H, K
  baselines    K: xuất tập test, nhập điểm công cụ đã công bố
  loao         L: leave-one-allele-out
  summary      bảng tóm tắt
  runner       chạy mọi thứ
"""
