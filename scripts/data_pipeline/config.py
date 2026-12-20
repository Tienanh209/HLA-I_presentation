# -*- coding: utf-8 -*-
"""
config.py — tham số và tiện ích dùng chung cho toàn bộ pipeline.

Mọi tham số của s1..s8 nằm ở đây. Sửa ở đây rồi chạy lại bước cần thiết;
s1 và s2 chạy một lần và lâu, s3 và s4 nhẹ nên chạy lại thoải mái.
"""
from __future__ import annotations

import hashlib
import json
import os
import time

BASE_DEFAULT = "/content/drive/MyDrive/s1156052/HLA-I_presentation"
AA = set("ACDEFGHIKLMNPQRSTVWY")
UA = {"User-Agent": "Mozilla/5.0 (s1156052 HLA-I presentation pipeline)"}

# Cấu hình để dựng lại BẢN v1 (37 allele, 9-mer, đã có trong datasets/final): truyền make_cfg(**V1_OVERRIDES).
V1_OVERRIDES = dict(VERSION="", LENGTHS=[9], TOP_K_ALLELES=41, MIN_POS_PER_ALLELE=500, MIN_STUDIES=5,
                    MAX_TOP_STUDY_SHARE=0.8, NESTED_FILTER=False, N_TRAIN_PROTEINS=600, N_VAL_PROTEINS=200,
                    N_TEST_PROTEINS=200, NEG_RATIO=20)

CFG = dict(
    BASE=BASE_DEFAULT,
    VERSION="_v2",           # hậu tố thư mục interim/final của bản đang dựng; "" = bản v1 (datasets/interim, datasets/final)

    # ------------------------- s1: thu thập ------------------------- #
    LIGAND_FILE=None,        # None = tự tìm trong datasets/raw, chưa có thì tải, lỗi thì hộp chọn tệp
    REFS_FILE=None,          # chỉ cần nếu tệp ligand không có cột ngày
    IEDB_URLS=[
        "https://www.iedb.org/downloader.php?file_name=doc/mhc_ligand_full_single_file.zip",
        "https://www.iedb.org/downloader.php?file_name=doc/mhc_ligand_full_csv.zip",
    ],
    PROTEOME_URL=("https://rest.uniprot.org/uniprotkb/stream?compressed=false&format=fasta"
                  "&query=%28proteome%3AUP000005640%29+AND+%28reviewed%3Atrue%29"),
    KEEP_LENGTHS=[8, 9, 10, 11],
    TIER_RULES=[(1, r"cellular.*mass spec"), (2, r"mass spec")],   # không khớp -> tier 3
    MAX_KEEP_TIER=2,         # s1 giữ tier <= giá trị này (mass-spec). Tier 3 (binding) không giữ.
    COLUMNS={},              # ghi đè tay nếu dò cột sai: {"peptide": "Epitope | Name", ...}

    # ------------------------- s2: protein -------------------------- #
    CLUSTER_TOOL="auto",     # auto | mmseqs | cdhit | none
    CLUSTER_IDENTITY=0.3,    # ngưỡng gom cụm tương đồng
    CLUSTER_COVERAGE=0.5,
    WARN_COMPONENT_FRAC=0.25,  # cảnh báo nếu một group chiếm quá tỉ lệ này của pool
    MAX_PROTEINS_PER_PEPTIDE=5,  # peptide khớp nhiều protein hơn mức này bị coi là "lang thang":
                                 # KHÔNG gộp protein của nó (tránh dây chuyền tạo group khổng lồ)
                                 # và loại khỏi dataset vì không gán được tập một cách sạch sẽ

    # ------------------------- s3: chọn ----------------------------- #
    LENGTHS=[8, 9, 10, 11],  # v2: các độ dài peptide của bài toán (bản v1 chỉ có 9)
    MAX_POS_TIER=1,          # nhãn dương dùng tier <= giá trị này (1 = cellular MS; 2 = thêm MS khác)
    TOP_K_ALLELES=100,       # v2: trần số allele (mục tiêu 80-100). v1: 41 (còn 37 sau lọc).
    ALLELES=None,            # None = top-K theo số dương; hoặc danh sách chỉ định tay
    MIN_POS_PER_ALLELE=100,  # v2, chốt 16/12/2026 sau khi đọc bảng [6.0] trên IEDB thật: số dương tính trên CẢ các độ dài
    MIN_STUDIES=2,           # (v1: 5)
    MAX_TOP_STUDY_SHARE=1.0,    # (v1: 0.8) 1.0 = không giới hạn: 82 allele đủ điều kiện; với 0.9 chỉ còn 55. Khoảng 27 allele có hơn 90%
                                # số dương từ MỘT nghiên cứu: điểm của chúng phụ thuộc một phòng thí nghiệm, phải báo cáo riêng
    MIN_LIGANDS_PER_PROTEIN=10,  # protein phải có tối thiểu ngần này peptide dương mới vào pool.
                                 # SỐ PROTEIN mỗi tập được cố định, nên ngưỡng này quyết định lượng dữ liệu:
                                 # ngưỡng 3 ~13 ligand/protein, ngưỡng 10 ~22, ngưỡng 20 ~35.
    MAX_GROUP_FRAC=0.25,         # bỏ qua group lớn hơn tỉ lệ này của tập nhỏ nhất, để một họ
                                 # protein không chiếm trọn một tập (và kết quả không phụ thuộc seed)
    N_TRAIN_PROTEINS=2000,   # v2 (v1: 600/200/200, bỏ khoảng 90% dữ liệu: pool có 7.065 protein, khoảng 250 nghìn dương)
    N_VAL_PROTEINS=400,
    N_TEST_PROTEINS=600,
    HOLDOUT_ALLELES=["HLA-B*27:05", "HLA-A*29:02", "HLA-B*44:03"],   # allele chưa từng thấy (E6):
                             # hai isolated + một twin (B*44:03, twin B*44:02 vẫn nằm trong train)
    N_HOLDOUT=3,
    T="2023-12-31",          # mốc thời gian, chốt TRƯỚC khi xem kết quả mô hình
    E=None,                  # None = ngày tải - 6 tháng

    # ------------------------- s1b: nguồn ngoài IEDB ------------------ #
    # Mỗi nguồn là một dict, ví dụ (đường dẫn tính từ datasets/raw/):
    #   dict(name="sarkizova2020", path="external/sarkizova2020.csv", peptide="peptide", allele="allele",
    #        pmid="31844290", date="2020-02-01", role="train")     # role: train (vào dữ liệu như IEDB) | ext_test (chỉ để kiểm tra)
    # Cột `allele` được chuẩn hoá về HLA-A*02:01. Nguồn ext_test: chỉ giữ cặp (peptide, allele) CHƯA có trong IEDB.
    EXTERNAL=[],

    # ------------------------- v3: ALLELE-FREE (s3_select_af, s4_build_af) -------------------- #
    # Bài toán: peptide có được HLA-I người trình diện không (không biết allele). Dùng thêm các bản ghi 'HLA class I' chưa gán allele.
    # Chạy với VERSION="_v3". Không cần s1b, s2 (đọc thẳng datasets/interim của v1).
    AF_MAX_POS_TIER=1,           # 1 = khối phổ trên tế bào (như v1); 2 = thêm các khối phổ khác (khoảng +45 nghìn peptide)
    AF_N_TRAIN_PROTEINS=3000,    # v1/v2: 600/200/200 và 2000/400/600. Pool allele-free: khoảng 12 nghìn protein có >= 10 ligand
    AF_N_VAL_PROTEINS=400,
    AF_N_TEST_PROTEINS=800,
    AF_DECOY_CONVENTION="legacy",  # "same-source-n1" for a freshly built AF811 pool
    NEG_RATIO_TRAIN=5,           # target for the archived train pool before deduplication
    NEG_RATIO_EVAL=20,           # ở val và test: 20 mỗi loại, khớp BigMHC (khoảng 1:20); ngưỡng chọn trên val cùng tỉ lệ với test
    # Nguồn ngoài chỉ để kiểm tra (ext_test), chỉ cần cột peptide, đường dẫn tính từ datasets/raw/:
    #   dict(name="pxd073207", path="external/pxd073207_mono.csv", peptide="peptide", date="2026-01-19")
    AF_EXTRA_DECOY_POOL=True,    # N1 của val/test lấy thêm từ protein chưa thuộc train/val/test (chia đôi theo băm); False = chỉ protein cùng tập
    AF_EXT_KEEP_KNOWN=True,      # True: ext_test giữ cả peptide đã có trong IEDB người (cờ ext_known); báo cáo cả "mới" (ext_novel) lẫn tất cả.
                                 # False: chỉ giữ peptide chưa có trong IEDB (v3 đầu tiên, rất nhỏ vì 80-100% peptide của dự án mới đã có trong IEDB)
    AF_EXT_KNOWN_MAX=20000,      # trần số peptide ext_known (đã có trong IEDB) giữ lại, lấy mẫu ngẫu nhiên; phần mới (ext_novel) giữ hết
    AF_EXTERNAL=[],

    # ------------------------- s4: dựng dataset --------------------- #
    NESTED_FILTER=True,      # v2: decoy không được là đoạn con / đoạn mẹ của ligand đã biết (cắt cụt ligand thường cũng là ligand)
    NEG_RATIO=20,            # số decoy mỗi loại trên mỗi peptide dương: 20 như v1, và khớp BigMHC (test: 45.409 ligand / 900.592 âm, khoảng 1:20).
                             # Không có chuẩn chung (MHCflurry 2.0 huấn luyện với 99 decoy mỗi hit cùng protein; nhiều bài khác 1:1 hoặc 1:5).
                             # Dựng 20 để có thể hạ xuống 1:1, 1:5, 1:10 khi đánh giá bằng cách đặt trọng số cho âm (xem plan, metrics.curves có tham số w).
    SEED=20260101,

    # ------------------------- s8: hình ------------------------------ #
    RUN_NAME="stage1",            # thư mục kết quả trong results/runs/
    DECOY_RUN="decoy",          # lần chạy riêng của thí nghiệm D
)


def make_cfg(**kw) -> dict:
    """Trả về bản sao của CFG, ghi đè bằng kw và biến môi trường CFG_JSON."""
    c = {k: (list(v) if isinstance(v, list) else dict(v) if isinstance(v, dict) else v)
         for k, v in CFG.items()}
    if os.environ.get("CFG_JSON"):
        c.update(json.loads(os.environ["CFG_JSON"]))
    c.update(kw)
    b = c["BASE"]
    assert "s1156052" in b.split(os.sep), f"BASE phải nằm trong thư mục s1156052 (đang là {b})"
    for d in dirs(c).values():
        os.makedirs(d, exist_ok=True)
    return c


def dirs(cfg: dict) -> dict:
    b = cfg["BASE"]
    v = cfg.get("VERSION", "")
    return dict(code=f"{b}/code", raw=f"{b}/datasets/raw", interim=f"{b}/datasets/interim{v}",
                interim_src=f"{b}/datasets/interim",        # đầu ra của s1 (IEDB gốc); s1b chép từ đây sang interim{v}
                final=f"{b}/datasets/final{v}", figures=f"{b}/figures",
                runs=f"{b}/results/runs", tables=f"{b}/results/tables", materials=f"{b}/materials")


class Log:
    """Nhật ký lọc: mỗi dòng ghi số bản ghi còn lại và số đã mất."""

    def __init__(self):
        self.rows = []

    def __call__(self, step, n, note="", reset=False):
        prev = n if (reset or not self.rows) else self.rows[-1]["rows"]
        self.rows.append(dict(step=step, rows=int(n), removed=int(prev - n), note=note))
        print(f"{step:<54}{n:>12,}  (-{prev - n:,}) {note}")

    def save(self, path):
        import pandas as pd
        pd.DataFrame(self.rows).to_csv(path, index=False)


def H(seed, s) -> int:
    """Băm xác định; KHÔNG dùng hash() của Python vì nó đổi giữa các lần chạy."""
    return int.from_bytes(hashlib.blake2b(f"{seed}|{s}".encode(), digest_size=8).digest(), "big")


def sha256_of(path, chunk=1 << 24) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def mark_done(path, **info):
    info["at"] = time.strftime("%Y-%m-%d %H:%M:%S")
    json.dump(info, open(path, "w"), indent=1, default=str)


def is_done(path) -> dict | None:
    return json.load(open(path)) if os.path.exists(path) else None


def read_fasta(path):
    """Trả về (ids, seqs); id là accession UniProt khi header có dạng sp|ACC|NAME."""
    ids, seqs, cur = [], [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur)); cur = []
                h = line[1:].split()[0]
                ids.append(h.split("|")[1] if h.count("|") >= 2 else h)
            else:
                cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    keep = [i for i, s in enumerate(seqs) if set(s) <= AA]
    return [ids[i] for i in keep], [seqs[i] for i in keep]
