"""Vẽ sơ đồ kiến trúc: Data collection + Input & features + GATv2 + Classification.

Chạy: python scripts/make_architecture_diagram.py  ->  docs/architecture.svg
Số liệu ở khối Data collection lấy từ scripts/data_pipeline (config.py, s1..s4) và CLAUDE.md.
"""
import random
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "docs" / "architecture.svg"
W, H = 1662, 1530
SHIFT = 340                      # phần cũ (3 khối) dời xuống để chừa chỗ cho Data collection
INK, GRAY = "#2B3A7A", "#7C8798"
BLUES = ["#DCE6F7", "#B9CDEE", "#8EAEE3", "#5B83CF", "#3B63B5", "#223E8A", "#F4F7FC"]
GREENS = ["#E4F0E8", "#BDD8C6", "#8FC0A0", "#5FA67A", "#3E8A5E", "#2A6B47", "#F4F9F6"]
AACOL = ["#F0D590", "#A8C4EE", "#A3C9B0", "#DFA0B3"]
TEAL, TEAL_BG = "#2F8F9D", "#E3F2F4"

o = []
add = o.append


def text(x, y, s, size=16, weight="normal", fill=INK, anchor="middle"):
    add(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{fill}" '
        f'text-anchor="{anchor}">{s}</text>')


def rect(x, y, w, h, rx=0, fill="#fff", stroke="none", sw=2):
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')


def line(x1, y1, x2, y2, stroke=GRAY, sw=3.5):
    add(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{stroke}" stroke-width="{sw}"/>')


def arrow(x1, y1, x2, y2, stroke=GRAY, sw=3.5):
    add(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{stroke}" stroke-width="{sw}" marker-end="url(#ah)"/>')


def poly_path(pts, stroke=GRAY, sw=3.5, head=True):
    d = "M" + " L".join(f"{x},{y}" for x, y in pts)
    add(f'<path d="{d}" fill="none" stroke="{stroke}" stroke-width="{sw}" stroke-linejoin="round"'
        + (' marker-end="url(#ah)"' if head else "") + "/>")


def circle(x, y, r, fill, stroke=INK, sw=2):
    add(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')


def tab(x, y, w, label, color, size=20):
    add(f'<path d="M{x},{y} H{x + w} L{x + w - 28},{y + 34} H{x} Z" fill="{color}"/>')
    text(x + 18, y + 25, label, size, "bold", "#fff", "start")


def grid(x0, y0, cols, rows, cell, gap, pal, seed):
    rnd = random.Random(seed)
    for r in range(rows):
        for c in range(cols):
            rect(x0 + c * (cell + gap), y0 + r * (cell + gap), cell, cell, 2.5,
                 rnd.choice(pal), "#5B6B8C", 0.8)


def cylinder(cx, cy, w, h, fill, stroke):
    e = h * 0.18
    add(f'<path d="M{cx - w / 2},{cy - h / 2 + e} V{cy + h / 2 - e} A{w / 2},{e} 0 0 0 {cx + w / 2},{cy + h / 2 - e} '
        f'V{cy - h / 2 + e} A{w / 2},{e} 0 0 0 {cx - w / 2},{cy - h / 2 + e} Z" fill="{fill}" stroke="{stroke}" stroke-width="2.5"/>')
    add(f'<ellipse cx="{cx}" cy="{cy - h / 2 + e}" rx="{w / 2}" ry="{e}" fill="#fff" fill-opacity=".55" stroke="{stroke}" stroke-width="2.5"/>')
    add(f'<path d="M{cx - w / 2},{cy} A{w / 2},{e} 0 0 0 {cx + w / 2},{cy}" fill="none" stroke="{stroke}" stroke-width="2"/>')


add(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
    f'font-family="Helvetica Neue, Helvetica, Arial, sans-serif">')
add('<defs><marker id="ah" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="5.5" markerHeight="5.5" orient="auto">'
    f'<path d="M0,0 L10,5 L0,10 Z" fill="{GRAY}"/></marker></defs>')
rect(0, 0, W, H, 0, "#fff")

# ===================================================================== #
#  0. DATA COLLECTION (mới)
# ===================================================================== #
rect(22, 42, 1618, 278, 22, "#fff", INK, 2.5)
tab(22, 42, 330, "Data collection", TEAL)

# nguồn
for i, (name, sub1, sub2) in enumerate([
        ("IEDB", "MHC ligand, mass-spec", "HLA-I eluted peptides"),
        ("UniProt", "Human proteome", "Swiss-Prot reviewed")]):
    y = 100 + i * 108
    rect(50, y, 235, 92, 14, "#F4F6FB", INK, 2)
    cylinder(88, y + 46, 40, 52, "#C9D7F2", INK)
    text(120, y + 36, name, 21, "bold", INK, "start")
    text(120, y + 58, sub1, 14, "normal", "#4A5878", "start")
    text(120, y + 77, sub2, 14, "normal", "#4A5878", "start")

steps = [
    ("1", "Collect &amp; filter", ["HLA class I only", "8–11-mer, mass-spec", "cellular MS = positive"], "s1_collect"),
    ("2", "Map to protein", ["peptide → protein", "cluster at 30% identity", "(MMseqs2) → group_id"], "s2_proteins"),
    ("3", "Select &amp; split", ["9-mer · 37 HLA-I alleles", "split by protein group:", "train / val / test", "+ temporal, held-out allele"], "s3_select"),
    ("4", "Generate decoys", ["20 per positive, per type", "N1 random proteome window", "N2 same source protein", "N3 shuffled positive"], "s4_build"),
]
xs = [345, 598, 851, 1104]
BW = 220
for (n, title, lines_, tag), x in zip(steps, xs):
    rect(x, 100, BW, 200, 16, TEAL_BG, TEAL, 2.5)
    circle(x + 26, 128, 14, TEAL, TEAL, 1)
    text(x + 26, 134, n, 17, "bold", "#fff")
    text(x + 48, 134, title, 18, "bold", INK, "start")
    for j, s in enumerate(lines_):
        text(x + 18, 175 + j * 26, s, 14.5, "normal", "#33405F", "start")
    text(x + BW - 14, 288, tag + ".py", 12, "normal", "#6B7C99", "end")

# nguồn -> bước 1 (hai mũi tên gộp)
poly_path([(285, 146), (315, 146), (315, 200), (343, 200)])
poly_path([(285, 254), (315, 254), (315, 200)], head=False)
for xa, xb in zip(xs[:-1], xs[1:]):
    arrow(xa + BW + 2, 200, xb - 2, 200)
arrow(xs[-1] + BW + 2, 200, 1366, 200)

# dataset
rect(1368, 100, 240, 200, 16, "#fff", INK, 2.5)
cylinder(1420, 160, 56, 70, "#C9D7F2", INK)
text(1500, 148, "Dataset", 22, "bold", INK, "start")
text(1500, 172, "9-mer + allele", 14, "normal", "#4A5878", "start")
for j, s in enumerate(["20,439 positives", "1,227,194 rows", "1 : 20 per decoy type"]):
    text(1388, 222 + j * 26, s, 15, "bold" if j < 2 else "normal", "#33405F", "start")
text(1388, 292, "label 1 = presented · 0 = decoy", 12.5, "normal", "#6B7C99", "start")

# dataset -> Input & features
poly_path([(1488, 302), (1488, 356), (365, 356), (365, SHIFT + 172)])
text(930, 347, "peptide 9-mer + label", 15, "normal", "#4A5878")

# ===================================================================== #
#  Ba khối cũ (dời xuống SHIFT)
# ===================================================================== #
add(f'<g transform="translate(0,{SHIFT})">')

# ---------- Input & features ----------
rect(22, 42, 1618, 328, 22, "#fff", INK, 2.5)
tab(22, 42, 298, "Input &amp; features", "#3B63B5")
for i, a in enumerate("GILGFVFTL"):
    c = ["#F0D590", "#A8C4EE", "#A3C9B0", "#DFA0B3"][[0, 1, 2, 3, 0, 1, 2, 3, 0][i]]
    rect(52 + i * 43, 188, 38, 38, 8, c, INK, 2)
    text(71 + i * 43, 214, a, 18, "bold", INK)
text(239, 256, "Peptide 9-mer", 24, "bold")
text(239, 282, "e.g. GILGFVFTL · no allele", 15, "normal", "#4A5878")
arrow(440, 207, 488, 207)

rect(497, 118, 222, 176, 20, "#E8E6FA", "#5B52C9", 3)
for y in (150, 190, 256):
    rect(520, y, 176, 30, 10, "#fff", "#5B52C9", 2)
    text(608, y + 21, "Encoder", 16, "bold")
for y in (230, 238, 246):
    circle(608, y, 2.6, "#5B52C9", "#5B52C9", 0)
text(694, 150, "❄", 26, "normal", "#5B52C9")
text(608, 325, "ESM C 300M", 24, "bold")
text(608, 349, "frozen · CLS/EOS dropped", 15, "normal", "#4F46B8")
arrow(730, 207, 780, 207)

grid(790, 127, 9, 9, 14, 2, BLUES, 3)
text(860, 327, "(9, 960)", 24, "bold")
arrow(940, 207, 990, 207)

rect(1007, 135, 28, 140, 6, "#A9C7F0", "#3F5FA8", 2)
arrow(1037, 207, 1068, 207, "#5B6B8C", 2.5)
rect(1072, 195, 26, 22, 7, "#A9C7F0", "#3F5FA8", 2)
arrow(1100, 207, 1131, 207, "#5B6B8C", 2.5)
rect(1135, 179, 28, 54, 7, "#A9C7F0", "#3F5FA8", 2)
text(1186, 218, "+", 38, "bold")
add('<path d="M1205,208 C1212,180 1222,180 1229,208 S1246,236 1253,206 S1262,184 1268,200" fill="none" stroke="#2F8F9D" stroke-width="3.5"/>')
add('<path d="M1235,214 C1240,196 1247,190 1253,206 S1262,222 1268,200" fill="none" stroke="#D4883A" stroke-width="3.5"/>')
for x, s in ((1020, "960"), (1085, "32"), (1149, "64")):
    text(x, 301, s, 16, "normal", "#4A5878")
text(1112, 334, "Linear 960 → 32 → 64", 22, "bold")
text(1112, 357, "+ learned position embedding", 15, "normal", "#4A5878")

grid(1336, 127, 4, 9, 14, 2, GREENS, 7)
text(1370, 327, "(9, 64)", 24, "bold")
poly_path([(1416, 205), (1606, 205), (1606, 388), (285, 388), (285, 575), (322, 575)])

# ---------- GATv2 ----------
rect(22, 405, 1618, 328, 22, "#fff", INK, 2.5)
tab(22, 405, 248, "GATv2 × 3 layers", "#D68A3C")
cols = ["#F0D590", "#A8C4EE", "#A3C9B0", "#DFA0B3"]
nx = [356 + i * 42.3 for i in range(9)]
for span, hgt in ((1, 24), (2, 44)):
    for i in range(9 - span):
        x1, x2 = nx[i], nx[i + span]
        add(f'<path d="M{x1:.1f},562 C{x1:.1f},{562 - hgt} {x2:.1f},{562 - hgt} {x2:.1f},562" fill="none" '
            f'stroke="#8FB1E3" stroke-width="2"/>')
for i, x in enumerate(nx):
    circle(round(x, 1), 576, 14, cols[[0, 1, 2, 3, 0, 1, 2, 3, 0][i]])
arrow(710, 575, 738, 575)
text(525, 639, "9 peptide nodes", 22, "bold")
text(525, 663, "edges |i − j| ≤ 2", 15, "normal", "#4A5878")

rect(738, 440, 885, 270, 22, "#F7E6DE", "#C0613F", 2.5)
text(764, 474, "GATv2 × 3 layers · 4 heads · d = 64", 20, "bold", "#8A3A22", "start")
for k, x in enumerate((770, 1057, 1344)):
    rect(x, 493, 246, 199, 18, "#E1F0E8", INK, 2.5)
    text(x + 123, 526, f"GATv2 layer {k + 1}", 22, "bold")
    cx, cy = x + 67, 598
    for (dx, dy) in ((-25, -21), (23, -21), (-24, 21), (24, 21)):
        line(cx, cy, cx + dx, cy + dy, "#5B7FC0", 2)
    circle(cx, cy, 12, "#D4883A")
    for (dx, dy), c in zip(((-25, -21), (23, -21), (-24, 21), (24, 21)), ("#4E9A6E", "#3B63B5", "#7B4FA0", "#2F9E96")):
        circle(cx + dx, cy + dy, 8, c)
    arrow(x + 112, 598, x + 147, 598, "#5B6B8C", 2.5)
    rect(x + 171, 572, 26, 14, 6, "#3B63B5", INK, 2)
    rect(x + 161, 592, 46, 14, 6, "#4E9A6E", INK, 2)
    rect(x + 171, 612, 26, 14, 6, "#7B4FA0", INK, 2)
    text(x + 123, 672, "attention + FFN", 17, "normal", "#4A5878")
arrow(1018, 593, 1054, 593)
arrow(1305, 593, 1341, 593)
poly_path([(1468, 710), (1468, 750), (285, 750), (285, 962), (322, 962)])

# ---------- Classification ----------
rect(22, 769, 1618, 363, 22, "#fff", INK, 2.5)
tab(22, 769, 224, "Classification", "#4E9A6E")
grid(330, 898, 4, 9, 11, 2, GREENS, 11)
arrow(396, 961, 434, 961)
rnd = random.Random(5)
for i in range(14):
    rect(441 + i * 15, 953, 14, 16, 2.5, rnd.choice(GREENS), "#5B6B8C", 0.8)
arrow(660, 961, 712, 961)
text(508, 1064, "9 × 64 = 576", 17, "normal", "#4A5878")
text(508, 1092, "Flatten", 24, "bold")

ins = [894 + i * 27 for i in range(6)]
hid = [908, 944, 980, 1016]
for yi in ins:
    for yh in hid:
        add(f'<line x1="743" y1="{yi}" x2="872" y2="{yh}" stroke="#8FB1E3" stroke-width="1.3"/>')
for yh in hid:
    add(f'<line x1="872" y1="{yh}" x2="1001" y2="962" stroke="#8FB1E3" stroke-width="1.6"/>')
for yi in ins:
    circle(743, yi, 10, "#A8C4EE", INK, 1.8)
for yh in hid:
    circle(872, yh, 10, "#A3C9B0", INK, 1.8)
circle(1001, 962, 11, "#D4883A", INK, 1.8)
text(872, 876, "ReLU · Dropout 0,2", 16, "normal", "#4A5878")
for x, s in ((743, "576"), (872, "128"), (1001, "1")):
    text(x, 1064, s, 17, "normal", "#4A5878")
text(872, 1092, "MLP head", 24, "bold")

arrow(1024, 962, 1098, 962)
rect(1107, 910, 117, 105, 14, "#fff", INK, 2.5)
line(1118, 962, 1214, 962, "#B8C2D6", 1.3)
add('<path d="M1118,1000 C1160,1000 1155,925 1214,925" fill="none" stroke="#D4883A" stroke-width="4"/>')
text(1165, 1092, "sigmoid", 24, "bold")
arrow(1234, 962, 1286, 962)
rect(1294, 918, 88, 88, 12, "#D64D3A", INK, 2.5)
text(1338, 981, "P", 46, "bold", "#fff")
text(1338, 1092, "P(presentation)", 24, "bold")

# ---------- Chú thích ----------
for x, fill, stroke, label in ((45, "#E8E6FA", "#5B52C9", "Frozen"), (256, "#E1F0E8", INK, "Trainable"),
                               (479, "#F7E6DE", "#C0613F", "GATv2 block")):
    rect(x, 1154, 26, 26, 6, fill, stroke, 2)
    text(x + 38, 1174, label, 19, "normal", "#4A5878", "start")

add("</g>")
add("</svg>")

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(o), encoding="utf-8")
print("đã ghi", OUT)
