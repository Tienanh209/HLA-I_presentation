"""Vẽ sơ đồ bài toán sinh học: peptide được HLA class I trình diện như thế nào.

Chạy: python scripts/make_biology_figure.py  ->  docs/biology.svg
Chuyển sang PDF cho LaTeX: rsvg-convert -f pdf docs/biology.svg -o manuscript/figures/biology.pdf
Phông chữ >= 24 đơn vị: ở bề rộng 6,5 inch của bài báo, chữ vẫn đạt khoảng 7 pt.
"""
import math
import random
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "docs" / "biology.svg"
W, H = 1600, 836
INK, GRAY, AMBER, GREEN, RED = "#2B3A7A", "#7C8798", "#D97706", "#2E7D32", "#B3202C"
BEADS = ["#F0D590", "#A8C4EE", "#A3C9B0", "#DFA0B3"]
TEAL = "#2F8F9D"

o = []
add = o.append


def text(x, y, s, size=26, weight="normal", fill=INK, anchor="middle"):
    add(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{fill}" text-anchor="{anchor}">{s}</text>')


def rect(x, y, w, h, rx=0, fill="#fff", stroke="none", sw=2.5):
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')


def circle(x, y, r, fill, stroke=INK, sw=2):
    add(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')


def path(d, stroke=GRAY, sw=4, fill="none", head=False):
    add(f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" stroke-linejoin="round" stroke-linecap="round"'
        + (' marker-end="url(#ah)"' if head else "") + "/>")


def arrow(x1, y1, x2, y2, stroke=GRAY, sw=4):
    path(f"M{x1},{y1} L{x2},{y2}", stroke, sw, head=True)


def step(x, y, n, label=None, lx=None, ly=None, anchor="middle"):
    circle(x, y, 20, AMBER, "#fff", 2)
    text(x, y + 8, str(n), 24, "bold", "#fff")
    if label:
        text(lx if lx is not None else x, ly if ly is not None else y + 44, label, 24, "normal", "#4A5878", anchor)


def bead_chain(x0, y0, n, colors, r=8, dx=17, wave=0.0, phase=0.0, amber=()):
    for i in range(n):
        y = y0 + wave * math.sin(i * 0.8 + phase)
        c = AMBER if i in amber else colors[i % len(colors)]
        circle(x0 + i * dx, y, r, c, INK, 1.2)


# ------------------------------------------------------------------ canvas
add(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
    'font-family="Helvetica Neue, Helvetica, Arial, sans-serif">')
add('<defs><marker id="ah" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="5.5" markerHeight="5.5" orient="auto">'
    f'<path d="M0,0 L10,5 L0,10 Z" fill="{GRAY}"/></marker></defs>')
rect(0, 0, W, H, 0, "#fff")

# ------------------------------------------------------------------ cell
CELL_Y = 168
rect(24, CELL_Y, 1552, 480, 30, "#F6F9FD", INK, 2.8)
add(f'<path d="M24,{CELL_Y + 30} Q24,{CELL_Y} 54,{CELL_Y} H560 L530,{CELL_Y + 44} H24 Z" fill="{TEAL}"/>')
text(46, CELL_Y + 32, "Antigen-presenting cell", 28, "bold", "#fff", "start")

# ------------------------------------------------------------------ 1. protein and proteasome
rnd = random.Random(4)
bead_chain(60, 420, 17, BEADS, r=9, dx=15, wave=14, phase=0.5)
text(185, 500, "Protein", 28, "bold")
# proteasome barrel
rect(372, 340, 100, 160, 30, "#C5CAE9", "#6F7BC0", 3)
for yy in (372, 404, 436, 468):
    path(f"M376,{yy} H468", "#6F7BC0", 4)
text(422, 540, "Proteasome", 28, "bold")
arrow(285, 420, 360, 420)
step(322, 384, 1, "cleavage", 322, 350)

# ------------------------------------------------------------------ 2. peptides, TAP
for k, yy in enumerate((366, 420, 474)):
    bead_chain(520, yy, 9, BEADS, r=8, dx=15, wave=3, phase=k)
text(585, 334, "Peptides (8-11 aa)", 28, "bold")
arrow(480, 420, 512, 420)
arrow(652, 420, 712, 420)
step(682, 384, 2, "transport", 676, 462)

# ER with TAP
rect(740, 236, 460, 370, 54, "#EDE7F6", "#B39DDB", 4)
text(970, 282, "Endoplasmic reticulum", 28, "bold", "#6B54A8")
rect(724, 376, 36, 88, 6, "#EDE7F6")
rect(718, 346, 48, 40, 18, "#6DAE72", "#2E7D32", 2.5)
rect(718, 454, 48, 40, 18, "#6DAE72", "#2E7D32", 2.5)
text(730, 530, "TAP", 26, "bold", GREEN, "middle")

# ------------------------------------------------------------------ 3. HLA-I groove with peptide
GX, GY = 970, 420
rect(GX - 112, GY - 46, 224, 92, 10, "#E3EAF7")
for dy in (-62, 40):
    rect(GX - 124, GY + dy, 248, 24, 12, "#9DB0DC", "#7E92CB", 2)
for i in range(9):
    c = AMBER if i in (1, 8) else BEADS[(i + 1) % 4]
    circle(GX - 96 + i * 24, GY, 11, c, INK, 1.4)
text(GX - 72, GY - 22, "P2", 24, "bold", AMBER)
text(GX + 96, GY - 22, "P9", 24, "bold", AMBER)
text(GX, GY + 98, "HLA-I groove", 28, "bold")
text(GX, GY + 132, "with pockets B and F", 24, "normal", "#4A5878")
step(GX - 152, GY, 3, "loading", GX - 152, GY + 58)

# ------------------------------------------------------------------ 4. export to the surface
path(f"M1204,{GY} H1448 V236", GRAY, 4, head=True)
circle(1267, GY, 24, "#DCE9F7", "#7FA0C8", 3)
circle(1267, GY, 8, AMBER, INK, 1)
step(1448, 330, 4, "export", 1480, 338, "start")
text(1448, CELL_Y + 40, "Cell surface", 26, "bold", INK)

# complex on the membrane
MX = 1448
rect(MX - 58, CELL_Y - 62, 22, 64, 8, "#9DB0DC", "#7E92CB", 2)
rect(MX + 36, CELL_Y - 62, 22, 64, 8, "#9DB0DC", "#7E92CB", 2)
rect(MX - 36, CELL_Y - 14, 72, 14, 2, "#E3EAF7")
for i in range(9):
    circle(MX - 32 + i * 8, CELL_Y - 24, 4.5, AMBER, INK, 0.8)
# the T cell
circle(MX, 44, 34, "#CFE3F2", INK, 2.8)
text(MX, 54, "T", 30, "bold", INK)
path(f"M{MX},78 V94 M{MX},94 L{MX - 18},{CELL_Y - 62} M{MX},94 L{MX + 18},{CELL_Y - 62}", INK, 4)
text(MX - 46, 54, "CD8+ T cell", 28, "bold", INK, "end")
step(MX - 150, 96, 5, "recognition", MX - 150, 134, "middle")
add('<!-- /biology -->')

# ------------------------------------------------------------------ bottom boxes
BY, BH = 678, 148
for x, w, title, lines, border in (
    (24, 488, "Few peptides are presented", ["It must survive the proteasome,", "pass TAP and fit the groove of", "one of the HLA alleles."], INK),
    (528, 488, "What is observed", ["Mass-spectrometry ligands from the", "surface are positives; random or", "shuffled peptides are decoys."], INK),
    (1032, 544, "What we predict", ["P(presented | peptide, allele)", "for 9-mers and 37 HLA-I alleles"], AMBER),
):
    rect(x, BY, w, BH, 16, "#fff", border, 3 if border == INK else 4)
    text(x + 20, BY + 34, title, 28, "bold", INK if border == INK else AMBER, "start")
    for k, ln in enumerate(lines):
        text(x + 20, BY + 66 + k * 27 if len(lines) == 3 else BY + 74 + k * 30, ln, 24 if len(lines) == 3 else 28,
             "normal" if k or len(lines) == 3 else "bold", "#4A5878" if len(lines) == 3 else INK, "start")

add("</svg>")
OUT.write_text("\n".join(o), encoding="utf-8")
print("đã ghi", OUT)
