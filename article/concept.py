"""Recreate Figure 1 from the two-file example, with no data dependencies.

Run python -B article/concept.py from the project root. ReportLab draws
the vector PDF with embedded DejaVu Sans. The PNG is a render of the PDF.
"""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
import shutil
import subprocess

from matplotlib import get_data_path
from pypdf import PdfReader
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

HERE = Path(__file__).resolve().parent
PDF, PNG = HERE / "concept.pdf", HERE / "build/concept.png"
W, H = 5.4 * 72, 238
NAVY, MUTED, GRID = "#17324A", "#405568", "#D8E0E6"
TEAL, COPPER, PURPLE, BLUE = "#006D68", "#AB461A", "#673493", "#145D8B"
WHITE = "#FFFFFF"


def need(test, why):
    if not test:
        raise ValueError(why)


def auc(scores, y):
    """Direct positive-negative pairs, with half credit for equal scores."""
    pos = [a for a, flag in zip(scores, y, strict=True) if flag]
    neg = [a for a, flag in zip(scores, y, strict=True) if not flag]
    return Q(sum(2 * (a > b) + (a == b) for a in pos for b in neg),
             2 * len(pos) * len(neg))


def audit():
    a = list(range(14, 0, -1))
    b = a.copy()
    b[2], b[7] = b[7], b[2]
    c = list(range(1, 31))
    d = c.copy()
    d[0], d[3] = d[3], d[0]
    fixed = [i == 0 for i in range(30)]
    gap2 = auc(c, fixed) - auc(d, fixed)
    need(gap2 == Q(-3, 29), "file 2")
    # All starts and ends may move one step in either direction. Select
    # four completions for display, and check the full set separately.
    nominal = (1, 4, 9, 12)
    all_gaps, rows, labels = {}, [], []
    for ends in product(*(range(t - 1, t + 2) for t in nominal)):
        i, j, k, l = ends
        need(0 <= i < j < k < l <= 14, "endpoints")
        y = [int(i <= t < j or k <= t < l) for t in range(14)]
        p = sum(y)
        need(0 < p < 14 and y[2] and not y[7], "fixed memberships")
        diff = sum((x - z) * f for x, z, f in zip(a, b, y, strict=True))
        gap1 = auc(a, y) - auc(b, y)
        need(diff == 5 and gap1 == Q(diff, p * (14 - p)), "file 1")
        gap = all_gaps[ends] = (gap1 + gap2) / 2
        if i == 1 and k == 9 and j >= 4 and l >= 12:
            u, v = j - 4, l - 12
            need(p == 6 + u + v and y[4] == u and y[12] == v, "extensions")
            need(gap == (Q(1, 2784) if u == v else Q(-1, 1421)), "macro gap")
            labels.append(y)
            rows.append((u, v, p, 14 - p, gap1, gap))
    need(len(all_gaps) == 81, "full domain count")
    need([(r[0], r[1]) for r in rows] == list(product((0, 1), repeat=2)), "order")
    template = labels[0].copy()
    template[4], template[12] = "u", "v"
    for (u, v, *_), y in zip(rows, labels, strict=True):
        need([{"u": u, "v": v}.get(z, z) for z in template] == y, "shared labels")
    for lock1, lock2 in product((0, 1), repeat=2):
        values = [g for z, g in all_gaps.items()
                  if (not lock1 or z[:2] == nominal[:2])
                  and (not lock2 or z[2:] == nominal[2:])]
        visible = [g for u, v, *_, g in rows if not (lock1 and u or lock2 and v)]
        need(len(values) == 9 ** (2 - lock1 - lock2), "lock domain")
        need(min(values) == min(visible) == (
            Q(1, 2784) if lock1 and lock2 else Q(-1, 1421)), "worst case")
        print("locks", (lock1, lock2), "feasible", len(values), "shown",
              len(visible), "minimum", min(values))
    return template, a, b, rows


def draw(template, a, b, rows):
    for font, stem in (("Regular", "DejaVuSans"), ("Bold", "DejaVuSans-Bold")):
        source = Path(get_data_path()) / "fonts/ttf" / (stem + ".ttf")
        pdfmetrics.registerFont(TTFont(font, str(source)))
    pdf = canvas.Canvas(str(PDF), pagesize=(W, H), pageCompression=1,
                        invariant=1, initialFontName="Regular", initialFontSize=8)
    pdf.setTitle("Shared labels and a reversal after one confirmation")
    pdf.setAuthor("")
    pdf.setCreator("ReportLab")

    # Coordinates below are in points from the upper left.
    boxes = []

    def text(x, y, value, size=8, color=NAVY, bold=False, align="left"):
        style = "Bold" if bold else "Regular"
        value = str(value)
        width = pdfmetrics.stringWidth(value, style, size)
        left = x - width * {"left": 0, "center": .5, "right": 1}[align]
        need(1 < left and left + width < W - 1 and size < y < H - 1, "bounds "+value)
        for x1, x2, y1, msg in boxes:
            if abs(y - y1) < size:
                need(x2 + .6 < left or left + width + .6 < x1, "overlap "+msg+" / "+value)
        boxes.append((left, left + width, y, value))
        pdf.setFont(style, size)
        pdf.setFillColor(HexColor(color))
        pdf.drawString(left, H - y, value)

    def line(x1, y1, x2, y2, color=GRID, weight=.5):
        pdf.setStrokeColor(HexColor(color))
        pdf.setLineWidth(weight)
        pdf.line(x1, H - y1, x2, H - y2)

    def rectangle(x, y, w, h, color, border=None):
        pdf.setFillColor(HexColor(color))
        if border:
            pdf.setStrokeColor(HexColor(border))
            pdf.setLineWidth(.7)
            pdf.setDash(2, 1.1)
        pdf.rect(x, H - y - h, w, h, fill=1, stroke=int(bool(border)))
        pdf.setDash()

    def key(x, y, w, h, kind):
        rectangle(x, y, w, h, {1: TEAL, 0: "#E5EBEF", 2: "#F5F0FA"}[kind],
                  PURPLE if kind == 2 else None)

    text(5, 12, "(a)  Shared labels in file 1", 9.7, bold=True)
    for x, kind, name in [(181, 1, "Positive"), (238, 0, "Negative"), (297, 2, "End extension")]:
        key(x, 5.1, 9, 7.5, kind)
        text(x + 12, 12, name, 7.9, MUTED)
    for y, name in [(27, "Row"), (41, "Label"), (55, "Rank A"), (67, "Rank B"), (80, "A − B")]:
        text(5, y, name, 8.1, MUTED if y == 27 else NAVY, y in (41, 80))
    step = (W - 53) / 14
    for i, (val, ra, rb) in enumerate(zip(template, a, b, strict=True)):
        x = 48 + (i + .5) * step
        optional = val in ("u", "v")
        ink = TEAL if i == 2 else COPPER if i == 7 else MUTED
        if ra != rb:
            rectangle(x - step / 2 + .7, 45.7, step - 1.4, 38.1,
                      "#E3F3F0" if i == 2 else "#FBEDE5")
        text(x, 27, i, 7.65, PURPLE if optional else MUTED, optional, "center")
        key(x - step / 2 + .7, 31.5, step - 1.4, 13.3, 2 if optional else val)
        text(x, 41, val, 8.5, PURPLE if optional else WHITE if val else MUTED,
             True, "center")
        for y, rank in [(55, ra), (67, rb)]:
            text(x, y, rank, 7.95, NAVY if ra != rb else MUTED, ra != rb, "center")
        diff = f"{ra-rb:+d}".replace("-", "−") if ra != rb else "0"
        text(x, 80, diff, 8.1, ink, ra != rb, "center")
    line(5, 85, W - 5, 85)
    text(5, 96.5, "Rank sum difference on positives = +5", 8.15, TEAL, True)
    text(W - 5, 96.5, "Positive count  p = 6 + u + v", 8.15, PURPLE, True, "right")

    text(5, 115, "(b)  Confirming event 1 fixes u = 0 and leaves v free", 9.7, bold=True)
    text(5, 128.7, "File 2 gap = −3/29 (fixed).   Macro AUROC gap = (file 1 gap − 3/29) / 2.", 8.25)
    # The displayed rows and all their values are generated by audit().
    zero, scale = 317, 56000
    rectangle(5, 150, W - 10, 35, "#EFF5FA")
    for x, title in [(32, "After lock"), (80, "u"), (99, "v"), (141, "p(14 − p)"),
                     (201, "File 1 gap"), (306, "Macro gap (A − B)")]:
        text(x, 145.5, title, 8.05, PURPLE if title in ("u", "v") else NAVY,
             True, "center")
    for y in (150, 185, 220):
        line(5, y, W - 5, y)
    line(zero, 150, zero, 220, MUTED, .7)
    for y, label, color in [(167.5, "Allowed", BLUE), (202.5, "Excluded", MUTED)]:
        text(31, y + 2.8, label, 8.05, color, True, "center")
        line(62.5, y - 9, 58.5, y - 9, color, .95)
        line(58.5, y - 9, 58.5, y + 9, color, .95)
        line(58.5, y + 9, 62.5, y + 9, color, .95)
    for index, (u, v, p, n, gap1, gap) in enumerate(rows):
        y = 158.75 + index * 17.5
        for x, val in [(80, u), (99, v), (141, f"{p} × {n}"), (201, gap1)]:
            text(x, y + 2.9, val, 8.35, PURPLE if x < 100 else NAVY,
                 x < 100, "center")
        x = zero + scale * float(gap)
        ink = TEAL if gap > 0 else COPPER
        line(zero, y, x, y, ink, 1.4)
        pdf.setFillColor(HexColor(ink))
        if gap > 0:
            pdf.circle(x, H - y, 2.55, fill=1, stroke=0)
            text(x + 5, y + 2.9, "+" + str(gap), 8.1, ink, True)
        else:
            rectangle(x - 2.3, y - 2.3, 4.6, 4.6, ink)
            text(x - 5, y + 2.9, "−" + str(-gap), 8.1, ink, True, "right")
    text(zero, 231.3, "0", 7.65, MUTED, align="center")
    text(274, 231.3, "B wins", 7.95, COPPER, True, "center")
    text(351, 231.3, "A wins", 7.95, TEAL, True, "center")
    pdf.showPage()
    pdf.save()


def inspect_pdf():
    result = PdfReader(str(PDF))
    need(len(result.pages) == 1, "page count")
    page = result.pages[0]
    need(abs(float(page.mediabox.width) - W) < .01 and
         abs(float(page.mediabox.height) - H) < .01, "PDF size")
    need(not list(page.images), "expected vectors")
    fonts = page["/Resources"]["/Font"].get_object()
    need(len(fonts) == 2, "fonts")
    for font in fonts.values():
        desc = font.get_object().get("/FontDescriptor")
        need(desc and "/FontFile2" in desc.get_object(), "unembedded font")
    text = page.extract_text()
    for word in ("Allowed", "Excluded", "p = 6 + u + v", "u = 0", "−3/29"):
        need(word in text, "text "+word)
    for label in ("+1/2784", "−1/1421", "5/48", "5/49", "7 × 7"):
        need(text.count(label) == 2, "multiplicity "+label)
    for field in (text, str(result.metadata)):
        need(not any(p in field.lower() for p in ("c:\\", "d:\\", "users/", "desktop/")),
             "path disclosure")
    PNG.parent.mkdir(exist_ok=True)
    renderer = shutil.which("pdftoppm")
    if renderer:
        subprocess.run([renderer, "-singlefile", "-png", "-r", "320", str(PDF),
                        str(PNG.with_suffix(""))], check=True)
    else:
        import pymupdf
        with pymupdf.open(PDF) as doc:
            doc[0].get_pixmap(dpi=320).save(PNG)
    for path in (PDF, PNG):
        print(path.name, sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    draw(*audit())
    inspect_pdf()
