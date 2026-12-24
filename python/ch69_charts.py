"""Write the seven figures of chapter 69 of Error Correction Coding as SVG files.

    python3 python/ch69_charts.py
    python3 python/ch69_charts.py --out figures

The numbers drawn come from ch69_case_study_bch_and_reed_solomon_in_standards.py: the
frames that hold the bytes of one outer word of the compact disc, the rows of a DVD block
that a burst damages, the lengths of the codes beside the full lengths of their fields,
the bytes of a G.709 row that 1,024 bits reach, and the chance of more errors than a code
corrects. The program stops when one of the counts no longer agrees with the drawing. The
two block diagrams show structure only. The drawing functions come from ch40_charts.py,
which also stops the program at any text that overlaps other text or runs past the edge.
Inside the hub that holds both this repository and the book's website, the default output
folder is the site's figure folder for the book. In a clone of this repository alone it is
a folder named figures in the working directory.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dot, line, rect, svg, text, wire
from ch48_charts import heading
from ch59_charts import axes
from ch69_case_study_bch_and_reed_solomon_in_standards import flagged_rows, offsets, tail

VIOLET = "var(--violet,#6b3fa0)"


def need(ok: bool, what: str) -> None:
    if not ok:
        raise SystemExit(f"the drawing no longer agrees with the model: {what}")


def note(x: float, y: float, s: str, anchor: str = "middle") -> str:
    return text(x, y, s, anchor, size=11, fill=TEXT3)


def block(x: float, y: float, w: float, h: float, lines: list, stroke: str = "currentColor") -> list:
    top = y + h / 2 + 4 - 8 * (len(lines) - 1)
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3, stroke=stroke),
            *(text(x + w / 2, top + 16 * i, s, "middle", size=11) for i, s in enumerate(lines))]


def scratch() -> str:
    """Byte number of one outer word against the frame that holds the byte."""
    off = offsets()
    hit = [j for j, o in enumerate(off) if 4 <= o <= 19]
    need(hit == [1, 2, 3, 4], "four bytes in frames 4 to 19")
    body = heading("One outer word of the compact disc, spread over 108 frames", "each dot is one byte, the band is a run of 16 lost frames", 640)
    x0, y0, x1, y1 = 80, 96, 610, 320
    sx = lambda f: x0 + 10 + f * 4.7
    sy = lambda j: y1 - 8 - j * 7.6
    body.append(rect(sx(4) - 2.3, y0, 15 * 4.7 + 4.6, y1 - y0, fill=BG2, stroke=RED, width=1, dash="3 3"))
    body += axes(x0, y0, x1, y1, range(0, 109, 12), range(0, 28, 9), sx, sy, "frame, counted from the encoding of the outer word", "byte of the word")
    body += [dot(sx(o), sy(j), RED if j in hit else CYAN, 3) for j, o in enumerate(off)]
    body += [text(sx(26), sy(2), "bytes 1 to 4 are lost", fill=RED, size=12),
             text(sx(62), sy(5), "the other 24 bytes arrive", fill=CYAN, size=12)]
    return svg("Bytes of one outer word of the compact disc against the frame that holds them", 372, body, 640)


def disc_path() -> str:
    """The two encoders and the two decoders of the compact disc with the delays between them."""
    body = heading("The compact disc code in both directions", "sound data enters at the top left and leaves at the bottom left", 720)
    xs = [20, 160, 300, 440, 580]
    top = [["outer encoder", "(28,24)"], ["delay byte j", "by 4j frames"], ["inner encoder", "(32,28)"], ["delay every", "other byte by 1"], ["disc"]]
    low = [["outer decoder", "(28,24)"], ["delay byte j", "by 4(27 - j)"], ["inner decoder", "(32,28)"], ["delay the", "others by 1"], ["reader"]]
    for i, x in enumerate(xs):
        w = 110 if i < 4 else 100
        body += block(x, 80, w, 52, top[i], GREEN if i in (0, 2) else "currentColor")
        body += block(x, 212, w, 52, low[i], CYAN if i in (0, 2) else "currentColor")
        if i < 4:
            body.append(line(x + w, 106, xs[i + 1] - 1, 106, arrow=True))
            body.append(line(xs[i + 1], 238, x + w + 1, 238, arrow=True))
    body.append(line(630, 132, 630, 211, arrow=True))
    body.append(text(618, 176, "scratches", "end", fill=RED, size=12))
    body.append(wire([(355, 264), (355, 300), (75, 300), (75, 265)], arrow=True, stroke=ORANGE))
    body.append(text(215, 292, "flags on declared words", "middle", fill=ORANGE, size=12))
    return svg("Encoders, delays and decoders of the compact disc", 326, body, 720)


def dvd_block() -> str:
    """The DVD block of 208 rows and 182 columns with the burst it always corrects."""
    start = 176
    need(flagged_rows(start, 2741) == 16 and 182 - start == 6, "sixteen declared rows")
    body = heading("One DVD block and a burst of 2,741 bytes", "bytes are read row by row, 182 to a row", 640)
    x0, y0, w, h = 60, 76, 300, 260
    kx, ky = w * 172 / 182, h * 192 / 208
    body += [rect(x0, y0, w, h, width=1.5),
             rect(x0 + kx, y0, w - kx, h, fill=BG2, stroke=GREEN),
             rect(x0, y0 + ky, w, h - ky, fill=BG2, stroke=CYAN)]
    row = h / 208
    s = 90
    first = y0 + s * row
    body += [rect(x0, first, w, 16 * row, fill=RED, stroke=RED, width=0.5)]
    body += [text(x0 + 140, y0 + 50, "192 x 172 data bytes", "middle"),
             text(400, y0 + 20, "10 inner check bytes a row", fill=GREEN),
             text(400, first + 6, "16 rows with more than", fill=RED),
             text(400, first + 22, "5 wrong bytes, declared", fill=RED),
             text(400, first + 46, "6 bytes of the first row"),
             text(400, first + 62, "15 rows of 182 bytes"),
             text(400, first + 78, "5 bytes of the last row"),
             text(400, y0 + ky + 14, "16 rows of outer checks", fill=CYAN)]
    body += [line(394, y0 + 16, x0 + w + 2, y0 + 16, stroke=GREEN, arrow=True),
             line(394, first + 10, x0 + w + 2, first + 10, stroke=RED, arrow=True),
             line(394, y0 + ky + 10, x0 + w + 2, y0 + ky + 10, stroke=CYAN, arrow=True)]
    body += [note(x0 + w / 2, y0 + h + 22, "182 columns"), note(400, first + 100, "17 rows are touched, 16 declared", "start")]
    return svg("A DVD block with a burst over seventeen rows", 372, body, 640)


def lengths() -> str:
    """Each word drawn beside the full length of its field."""
    codes = [("CD inner", 32, 28, 255), ("CD outer", 28, 24, 255), ("DVD inner", 182, 172, 255), ("DVD outer", 208, 192, 255),
             ("QR 1-H", 26, 9, 255), ("CCSDS", 255, 223, 255), ("G.709", 255, 239, 255), ("Ethernet 528", 528, 514, 1023),
             ("Ethernet 544", 544, 514, 1023), ("DVB-S2 short", 3240, 3072, 16383), ("DVB-S2 normal", 58320, 58192, 65535)]
    body = heading("Sent symbols and dropped symbols of each code", "a full bar is the full length n = q - 1 of the field in use", 700)
    x0, full = 130, 400
    for i, (name, n, k, big) in enumerate(codes):
        y = 72 + 26 * i
        body += [text(x0 - 10, y + 12, name, "end", size=12),
                 rect(x0, y, full, 16, stroke=TEXT3, dash="3 3"),
                 rect(x0, y, full * k / big, 16, fill=CYAN, stroke=CYAN, width=0.5),
                 rect(x0 + full * k / big, y, full * (n - k) / big, 16, fill=ORANGE, stroke=ORANGE, width=0.5),
                 text(x0 + full + 12, y + 12, f"{n} of {big}", mono=True, size=11)]
    y = 72 + 26 * len(codes) + 14
    body += [rect(130, y, 14, 12, fill=CYAN, stroke=CYAN), text(150, y + 10, "message"),
             rect(240, y, 14, 12, fill=ORANGE, stroke=ORANGE), text(260, y + 10, "check symbols"),
             rect(400, y, 14, 12, stroke=TEXT3, dash="3 3"), text(420, y + 10, "dropped")]
    return svg("Lengths of the codes beside the full lengths of their fields", y + 30, body, 700)


def row_burst() -> str:
    """Bytes of a G.709 row reached by 1,024 bits that begin inside a byte."""
    touched = {}
    for b in range(129):
        touched[b % 16] = touched.get(b % 16, 0) + 1
    need(touched[0] == 9 and all(touched[c] == 8 for c in range(1, 16)), "nine bytes in one sub-row")
    body = heading("1,024 bits in a G.709 row, begun one bit late", "each column is one of the 16 interleaved words, read line by line", 640)
    x0, y0, a, b = 60, 92, 26, 22
    for r in range(9):
        for c in range(16):
            i = 16 * r + c
            whole = 1 <= i <= 127
            part = i in (0, 128)
            fill = RED if whole else (ORANGE if part else "none")
            body.append(rect(x0 + c * a, y0 + r * b, a, b, fill=fill, stroke="currentColor", width=0.6))
    body += [text(x0 + 13, y0 - 8, "1", "middle", mono=True, size=11), text(x0 + 15 * a + 13, y0 - 8, "16", "middle", mono=True, size=11)]
    x = x0 + 16 * a
    body += [text(x + 14, y0 + 15, "first byte, 7 bits", fill=ORANGE), text(x + 14, y0 + 92, "127 whole bytes", fill=RED),
             text(x + 14, y0 + 8 * b + 15, "last byte, 1 bit", fill=ORANGE)]
    body += [line(x0 + 13, y0 + 9 * b + 22, x0 + 13, y0 + 9 * b + 2, arrow=True),
             text(x0, y0 + 9 * b + 38, "word 1 has 9 wrong bytes, one more than t = 8")]
    return svg("The bytes of a G.709 row that 1,024 unaligned bits reach", y0 + 9 * b + 56, body, 640)


def satellite_frame() -> str:
    """One DVB-S2 frame: dropped zeros, data, outer checks and inner checks."""
    need(58320 - 58192 == 16 * 8 and 65535 - 58320 == 7215, "the frame of rate 9/10")
    body = heading("The normal DVB-S2 frame at inner rate 9/10", "widths are not to scale", 700)
    y, h = 104, 44
    parts = [(30, 120, ["7,215 zeros", "not sent"], TEXT3), (150, 270, ["58,192 bits", "data"], CYAN),
             (420, 100, ["128 bits", "BCH checks"], ORANGE), (520, 150, ["6,480 bits", "LDPC checks"], GREEN)]
    for x, w, lines, colour in parts:
        body.append(rect(x, y, w, h, fill="none" if colour == TEXT3 else BG2, stroke=colour, width=1.5, dash="3 3" if colour == TEXT3 else ""))
        body += [text(x + w / 2, y + 18, lines[0], "middle", mono=True, size=11), text(x + w / 2, y + 35, lines[1], "middle", size=11)]
    def span(xa: float, xb: float, yy: float, s: str) -> list:
        return [line(xa, yy, xb, yy), line(xa, yy - 5, xa, yy + 5), line(xb, yy - 5, xb, yy + 5), text((xa + xb) / 2, yy + 18, s, "middle")]
    body += span(150, 520, 168, "shortened BCH word, 58,320 bits")
    body += span(30, 520, 208, "full BCH word of GF(2^16), 65,535 bits")
    body += [line(150, 82, 670, 82), line(150, 77, 150, 87), line(670, 77, 670, 87), text(410, 74, "sent frame, 64,800 bits", "middle")]
    return svg("The parts of a normal DVB-S2 frame", 246, body, 700)


def chances() -> str:
    """Chance of more than t wrong symbols against the symbol error rate, both logarithmic."""
    codes = [("CD inner (32,28), t = 2", 32, 2, TEXT3), ("Ethernet (528,514), t = 7", 528, 7, ORANGE),
             ("DVD outer (208,192), t = 8", 208, 8, GREEN), ("G.709 (255,239), t = 8", 255, 8, RED),
             ("Ethernet (544,514), t = 15", 544, 15, CYAN), ("CCSDS (255,223), t = 16", 255, 16, VIOLET),
             ("QR 1-H (26,9), t = 8", 26, 8, "currentColor")]
    need(f"{tail(255, 8, 1e-3):.2e}" == "8.73e-12", "the G.709 value at 0.001")
    body = heading("Chance that a word has more than t wrong symbols", "independent symbol errors, both axes logarithmic", 720)
    x0, y0, x1, y1 = 80, 96, 480, 376
    sx = lambda e: x0 + (e + 4) * (x1 - x0) / 3
    sy = lambda e: y1 + e * (y1 - y0) / 20
    for e in range(-4, 0):
        body += [line(sx(e), y1, sx(e), y1 + 5), text(sx(e), y1 + 20, {-4: "0.0001", -3: "0.001", -2: "0.01", -1: "0.1"}[e], "middle", mono=True, size=11)]
    sy = lambda e: y0 - e * (y1 - y0) / 20
    for e in range(-20, 1, 4):
        body += [line(x0 - 5, sy(e), x0, sy(e)), text(x0 - 9, sy(e) + 4, "1" if e == 0 else f"1e{e}", "end", mono=True, size=11)]
        body.append(line(x0, sy(e), x1, sy(e), stroke=TEXT3, width=0.3))
    body += [line(x0, y0, x0, y1), line(x0, y1, x1, y1), text((x0 + x1) / 2, y1 + 40, "symbol error rate", "middle"),
             text(x0 - 40, y0 - 14, "chance of more than t errors")]
    for i, (name, n, t, colour) in enumerate(codes):
        pts = []
        for step in range(301):
            e = -4 + step / 100
            v = math.log10(tail(n, t, 10 ** e))
            if v >= -20:
                pts.append((sx(e), sy(min(v, 0))))
        body.append(wire(pts, stroke=colour, width=1.8))
        y = 116 + 24 * i
        body += [line(500, y - 4, 520, y - 4, stroke=colour, width=2.4), text(526, y, name, size=11)]
    return svg("Chance of more than t symbol errors against the symbol error rate for seven codes", 432, body, 720)


CHARTS = {"fig-69-1-scratch.svg": scratch, "fig-69-2-disc-path.svg": disc_path, "fig-69-3-dvd-block.svg": dvd_block,
          "fig-69-4-satellite-frame.svg": satellite_frame, "fig-69-5-row-burst.svg": row_burst,
          "fig-69-6-lengths.svg": lengths, "fig-69-7-failure.svg": chances}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=default_out())
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name))


if __name__ == "__main__":
    main()
