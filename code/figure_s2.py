"""Draw the editable vector Figure S2 directly from the computed S14A rows."""
import os
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from permutation_simulations import SHIFTS

INK, DIM, GRID = "#14171B", "#525A64", "#E0E5E8"
COLORS = ("#0072B2", "#D05B00")


def fonts():
    """Embed the original Arial pair where installed, with portable fallbacks."""
    for directory, normal, bold in (
        (Path("/System/Library/Fonts/Supplemental"), "Arial.ttf", "Arial Bold.ttf"),
        (Path(os.getenv("WINDIR", "C:/Windows")) / "Fonts", "arial.ttf", "arialbd.ttf"),
        (Path("/usr/share/fonts/truetype/msttcorefonts"), "Arial.ttf", "Arial_Bold.ttf"),
        (Path("/usr/share/fonts/truetype/liberation2"), "LiberationSans-Regular.ttf",
         "LiberationSans-Bold.ttf"),
    ):
        if (directory / normal).is_file() and (directory / bold).is_file():
            pdfmetrics.registerFont(TTFont("S2Regular", str(directory / normal)))
            pdfmetrics.registerFont(TTFont("S2Bold", str(directory / bold)))
            return "S2Regular", "S2Bold"
    return "Helvetica", "Helvetica-Bold"


def draw_figure(path, rows):
    regular, bold = fonts()
    c = Canvas(str(path), pagesize=(760, 322), initialFontName=regular,
               invariant=1, pageCompression=1)
    c.setTitle("Figure S2. CovaMSA permutation calibration across mean shifts")
    c.setAuthor("CovaMSA")

    def text(x, y, value, size, strong=False, align="center", color=INK):
        c.setFont(bold if strong else regular, size)
        c.setFillColor(HexColor(color))
        draw = {"left": c.drawString, "center": c.drawCentredString,
                "right": c.drawRightString}[align]
        draw(x, y, str(value))

    def line(x, y, u, v, color=INK, width=1, pattern=None):
        c.setDash(pattern or [])
        c.setLineWidth(width)
        c.setStrokeColor(HexColor(color))
        c.line(x, y, u, v)

    def point(x, y, group, outline=False, radius=3.5):
        c.setLineWidth(1.55)
        c.setDash([])
        c.setStrokeColor(HexColor(COLORS[group]))
        c.setFillColor(HexColor("#FFFFFF" if outline else COLORS[group]))
        if group == 0:
            c.circle(x, y, radius, stroke=1, fill=1)
        else:
            half = .87 * radius
            c.rect(x - half, y - half, 2 * half, 2 * half, stroke=1, fill=1)

    groups = [rows[:len(SHIFTS)], rows[len(SHIFTS):]]
    for panel, label in enumerate(("Rejection rate (%)", "Squared Bures distance")):
        origin = panel * 378
        left, right, bottom, top = origin + 59, origin + 368, 50, 265

        def xx(shift):
            return left + 13 + (right - left - 26) * shift / 2

        def yy(value):
            return bottom + (top - bottom) * value / (.7 if panel else 7)

        text(origin + 6, 292, "AB"[panel], 23, True, "left")
        c.saveState()
        c.translate(origin + 17, 157)
        c.rotate(90)
        text(0, 0, label, 14, True)
        c.restoreState()
        for tick in range(8):
            y = yy(tick / 10 if panel else tick)
            if panel == 0 and tick == 5:
                line(left, y, right, y, DIM, 1.3, [4, 3])
            elif tick:
                line(left, y, right, y, GRID, .65)
            line(left - 4, y, left, y)
            text(left - 9, y - 4.3, f"{tick / 10:.1f}" if panel else tick, 12.6, align="right")
        line(left, bottom, left, top, INK, 1.15)
        line(left, bottom, right, bottom, INK, 1.15)
        for shift in SHIFTS:
            x = xx(shift)
            line(x, bottom, x, bottom - 4)
            text(x, bottom - 18, f"{shift:.1f}", 12.5)
        text((left + right) / 2, 8, "Mean shift per metabolite (SD)", 14, True)

        # S14A columns E–G (percent), H and J. The source plot used ten
        # decimal places and separated coincident symbols by four points per side.
        for column in ((7, 9) if panel else (4,)):
            hollow = column == 7
            for j, data in enumerate(groups):
                pts = [(xx(row[1]) + (2 * j - 1) * 4,
                        yy(round(float(row[column]) * (1 if panel else 100), 10)))
                       for row in data]
                for start, end in zip(pts, pts[1:]):
                    line(*start, *end, COLORS[j], 1.7 if hollow else 2,
                         [5, 3.6] if hollow else None)
                for (x, y), row in zip(pts, data, strict=True):
                    if panel == 0:
                        low, high = (yy(round(100 * value, 10)) for value in row[5:7])
                        line(x, low, x, high, COLORS[j], 1.12)
                        for cap in (low, high):
                            line(x - 3.1, cap, x + 3.1, cap, COLORS[j], 1.15)
                    point(x, y, j, hollow)

    text(43, 297, "Cases/controls", 12.3, True, "left")
    for j, data in enumerate(groups):
        x = 145 + 76 * j
        point(x, 301, j, radius=3.8)
        text(x + 10, 296.6, data[0][0], 12.6, True, "left", COLORS[j])
    line(298, 301, 317, 301, DIM, 1.35, [4, 3])
    text(322, 296.6, "5% level", 12.2, False, "left", DIM)
    line(431, 301, 457, 301, INK, 1.8, [5, 3])
    text(463, 296.6, "Observed", 12.8, False, "left")
    line(546, 301, 572, 301, INK, 2)
    text(578, 296.6, "Permutation 95th percentile", 12.5, False, "left")
    c.showPage()
    c.save()
