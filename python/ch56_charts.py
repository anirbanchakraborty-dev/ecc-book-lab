"""Write the eight figures of chapter 56 of Error Correction Coding as SVG files.

    python3 python/ch56_charts.py
    python3 python/ch56_charts.py --out figures

Every value drawn comes from ch56_case_study_crc_in_links_and_storage.py: the
check fields of the worked frames, the register of the USB token, the lengths
at which each generator loses distance, and the sector with its protection
information. The drawing functions come from ch40_charts.py and
ch48_charts.py, and the first of them also stops the program at any text that
overlaps other text or runs past the edge. Inside the hub that holds both this
repository and the book's website, the default output folder is the site's
figure folder for the book. In a clone of this repository alone it is a folder
named figures in the working directory.
"""

import argparse
import math
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, line, r, rect, svg, text, wire)
from ch48_charts import heading
from ch56_case_study_crc_in_links_and_storage import (ARP, CRC16_DLLP, CRC16_T10, CRC16_USB, CRC32, CRC32C,
                                                      CRC5_USB, SECTOR, bit_crc_states, bits, crc32, crc_left,
                                                      little, shortest, token, usb_crc)

W = 680


def expect(what: str, computed, drawn) -> None:
    if computed != drawn:
        raise SystemExit(f"{what} changed: computed {computed}, the figure draws {drawn}")


def caption(y: float, s: str) -> str:
    return text(W / 2, y, s, "middle", size=11, fill=TEXT3)


def field(x: float, y: float, w: float, name: str, size: str, kind: str) -> list:
    """One field of a packet: covered by the check, the check itself, or outside it."""
    fill, stroke, width, dash = {"in": (BG2, GREEN, 1.4, ""), "check": ("none", ORANGE, 2, ""),
                                 "out": ("none", TEXT3, 0.9, "4 3")}[kind]
    hue = {"in": "", "check": ORANGE, "out": TEXT3}[kind]
    return [rect(x, y, w, 36, fill=fill, stroke=stroke, width=width, dash=dash),
            text(x + w / 2, y + 15, name, "middle", size=11, fill=hue, weight_="600" if kind == "check" else ""),
            text(x + w / 2, y + 29, size, "middle", size=10, fill=hue or TEXT3)]


def coverage() -> str:
    body = heading("The bytes each check covers", "field widths are not to scale", W)
    rows = [
        ("Ethernet frame", [("preamble", "8 bytes", "out", 74), ("to", "6", "in", 44), ("from", "6", "in", 44),
                            ("type", "2", "in", 44), ("data and padding", "46 to 1,500", "in", 200),
                            ("FCS", "4", "check", 60)]),
        ("USB token", [("packet id", "8 bits", "out", 74), ("address", "7 bits", "in", 88),
                       ("endpoint", "4 bits", "in", 88), ("CRC-5", "5 bits", "check", 70)]),
        ("USB data packet", [("packet id", "8 bits", "out", 74), ("data", "0 to 1,024 bytes", "in", 260),
                             ("CRC-16", "2 bytes", "check", 70)]),
        ("PCIe packet", [("sequence", "2 bytes", "in", 74), ("header", "12 or 16", "in", 88),
                         ("data", "may be absent", "in", 130), ("ECRC", "4, optional", "in", 100),
                         ("LCRC", "4 bytes", "check", 70)]),
        ("iSCSI PDU", [("header", "48 or more", "in", 88), ("digest", "4", "check", 60),
                       ("data and padding", "up to 16,777,215 bytes", "in", 200), ("digest", "4", "check", 60)]),
        ("Disk sector", [("data", "512 bytes", "in", 260), ("guard", "2", "check", 60),
                         ("app. tag", "2", "out", 64), ("ref. tag", "4", "out", 64)]),
    ]
    y = 64
    for name, fields in rows:
        body.append(text(136, y + 22, name, "end", size=12))
        x = 150
        for label, size, kind, w in fields:
            body += field(x, y, w, label, size, kind)
            x += w + 3
        y += 52
    y += 4
    for x, kind, label in ((150, "in", "covered"), (270, "check", "the check"), (400, "out", "not covered by it")):
        fill, stroke, dash = {"in": (BG2, GREEN, ""), "check": ("none", ORANGE, ""),
                              "out": ("none", TEXT3, "4 3")}[kind]
        body += [rect(x, y, 22, 14, fill=fill, stroke=stroke, width=1.4, dash=dash),
                 text(x + 30, y + 11, label, size=11, fill=TEXT3)]
    return svg("Six packets drawn as rows of fields, showing which fields each check covers", y + 30, body, W)


def fcs_order() -> str:
    value = crc32(ARP)
    expect("the FCS of the ARP request", little(value), "581eed47")
    body = heading("From the register to the wire", "CRC-32 of the 60-byte ARP request", W)
    regs = [f"{value >> s & 255:02X}" for s in (24, 16, 8, 0)]
    sent = [f"{b:02X}" for b in value.to_bytes(4, "little")]
    xs = [230 + 88 * i for i in range(4)]
    body.append(text(214, 86, "register", "end"))
    body.append(text(214, 178, "sent bytes", "end"))
    for i in range(4):
        body += [rect(xs[i], 66, 80, 30, stroke=CYAN, width=1.4),
                 text(xs[i] + 40, 86, regs[i], "middle", mono=True, size=14),
                 rect(xs[i], 158, 80, 30, fill=BG2, stroke=ORANGE, width=1.4),
                 text(xs[i] + 40, 178, sent[i], "middle", mono=True, size=14)]
        body.append(line(xs[i] + 40, 97, xs[3 - i] + 40, 155, TEXT3, 1.2, arrow=True))
    body += [text(xs[0], 60, "bit 31", size=10, fill=TEXT3), text(xs[3] + 80, 60, "bit 0", "end", size=10, fill=TEXT3)]
    body.append(text(xs[3] + 92, 178, "last", size=11, fill=TEXT3))
    first = bits(0x58, 8)
    expect("the bits of the first byte", first, [0, 0, 0, 1, 1, 0, 1, 0])
    body += [wire([(xs[0] + 40, 189), (xs[0] + 40, 222)], True, TEXT3, 1.2),
             text(214, 244, "first byte, bit by bit", "end")]
    for i, b in enumerate(first):
        body += [rect(230 + 34 * i, 226, 34, 27, stroke=ORANGE, width=1),
                 text(247 + 34 * i, 244, str(b), "middle", mono=True, size=13),
                 text(247 + 34 * i, 269, r(f"x^{31 - i}"), "middle", size=11, fill=TEXT3)]
    body.append(line(520, 239, 580, 239, TEXT3, 1.2, arrow=True))
    body.append(text(590, 243, "time", size=11, fill=TEXT3))
    body.append(caption(298, "low byte first and low bit first puts the coefficient of the highest power on the wire first"))
    return svg("The register 47ED1E58 is sent as the bytes 58 1E ED 47, each byte low bit first", 312, body, W)


def usb_token() -> str:
    t = token(0x70, 4)
    states = [31] + bit_crc_states(t, CRC5_USB)
    check = usb_crc(t, CRC5_USB)
    expect("the CRC-5 of the IN token", check, "01110")
    body = heading("The register while an IN token passes", "address 70 and endpoint 4, both in hexadecimal", W)
    x0, cw = 156, 36
    for a, b, name, hue in ((1, 8, "address", GREEN), (8, 12, "endpoint", CYAN)):
        body += [line(x0 + a * cw + 3, 76, x0 + b * cw - 3, 76, hue, 2),
                 text(x0 + (a + b) / 2 * cw, 69, name, "middle", size=11, fill=hue)]
    body += [text(x0 - 10, 98, "bit sent", "end"), text(x0 - 10, 98 + 5 * 13 + 8, "register", "end")]
    for i, state in enumerate(states):
        x = x0 + i * cw
        if i:
            body += [rect(x, 81, cw, 25, fill=BG2, stroke=TEXT3, width=0.8),
                     text(x + cw / 2, 98, str(t[i - 1]), "middle", mono=True, size=13)]
        for k in range(5):
            bit = state >> (4 - k) & 1
            body += [rect(x, 116 + 23 * k, cw, 23, stroke=ORANGE if i == 11 else TEXT3, width=1.6 if i == 11 else 0.6),
                     text(x + cw / 2, 132 + 23 * k, str(bit), "middle", mono=True, size=12)]
    body += [text(x0 + cw / 2, 248, "start", "middle", size=10, fill=TEXT3),
             text(x0 + 11.5 * cw, 248, "end", "middle", size=10, fill=ORANGE),
             text(x0 - 10, 286, "inverted and sent", "end")]
    for k, c in enumerate(check):
        body += [rect(x0 + (7 + k) * cw, 268, cw, 25, stroke=ORANGE, width=1.6),
                 text(x0 + (7.5 + k) * cw, 285, c, "middle", mono=True, size=13)]
    body.append(line(x0 + 11.5 * cw, 253, x0 + 11.5 * cw, 266, TEXT3, 1.2, arrow=True))
    body.append(caption(318, "the top cell of the register is its high end, and it is the first of the five check bits to leave"))
    return svg("The five-bit register after each of the eleven bits of a USB IN token", 332, body, W)


def replay() -> str:
    body = heading("One damaged packet on a PCI Express link", "time runs downward", W)
    xs, xr = 250, 470
    top, bottom = 82, 372
    body += [text(xs, 72, "sender", "middle", weight_="600"), text(xr, 72, "receiver", "middle", weight_="600"),
             text(110, 72, "replay buffer", "middle", weight_="600"),
             line(xs, top, xs, bottom, "currentColor", 1.6), line(xr, top, xr, bottom, "currentColor", 1.6)]

    def send(y, label, hue, note):
        return [line(xs + 3, y, xr - 5, y + 24, hue, 1.8, arrow=True),
                text((xs + xr) / 2, y - 3, label, "middle", size=11, fill=hue),
                text(xr + 12, y + 28, note, size=11, fill=hue)]

    def back(y, label, hue):
        return [line(xr - 3, y, xs + 5, y + 24, hue, 1.8, dash="6 3", arrow=True),
                text((xs + xr) / 2, y - 3, label, "middle", size=11, fill=hue)]

    body += send(92, "packet 5", GREEN, "kept")
    body += send(126, "packet 6, a bit in error", RED, "LCRC fails, dropped")
    body += send(160, "packet 7", ORANGE, "out of order, dropped")
    body += back(206, "Nak 5", RED)
    body += send(252, "packet 6 again", GREEN, "kept")
    body += send(286, "packet 7 again", GREEN, "kept")
    body += back(332, "Ack 7", CYAN)
    for y, held in ((96, "5"), (130, "5 6"), (164, "5 6 7"), (236, "6 7"), (362, "empty")):
        body.append(text(110, y, held, "middle", mono=True, size=13))
    body += [line(128, 232, xs - 8, 232, TEXT3, 0.9, "3 3"), line(138, 358, xs - 8, 358, TEXT3, 0.9, "3 3")]
    body.append(caption(396, "a Nak carries the number of the last good packet, so it releases 5 and asks for all after it"))
    return svg("Packet 6 is damaged, a Nak returns, and packets 6 and 7 are sent again from the replay buffer", 410,
               body, W)


def distances() -> str:
    body = heading("The distance each generator keeps", "data bits on a logarithmic scale", W)
    x0, x1, low, high = 150, 636, 0.9, 6.0

    def at(n):
        return x0 + (min(max(math.log10(n), low), high) - low) / (high - low) * (x1 - x0)

    def end(g, w, limit):
        return shortest(g, w, limit) - g.bit_length()

    rows = [
        ("USB CRC-5", [(end(CRC5_USB, 2, 40), "3")], [(11, "token")]),
        ("USB CRC-16", [(end(CRC16_USB, 2, 40000), "4")], [(8192, "1,024 bytes")]),
        ("PCIe DLLP CRC-16", [(end(CRC16_DLLP, 4, 200), "5"), (end(CRC16_DLLP, 3, 1000), "4"),
                              (end(CRC16_DLLP, 2, 70000), "3")], [(32, "Ack")]),
        ("T10 CRC-16", [(end(CRC16_T10, 3, 1000), "4 or more"), (end(CRC16_T10, 2, 70000), "3")],
         [(4096, "512 bytes")]),
        ("CRC-32", [(end(CRC32, 4, 4000), "5 or more"), (end(CRC32, 3, 92000), "4"), (10 ** 7, "3")],
         [(480, "short frame"), (12112, "long frame")]),
        ("CRC-32C", [(end(CRC32C, 4, 6000), "6 or more"), (10 ** 7, "4")],
         [(384, "header"), (32768, "4,096 bytes")]),
    ]
    expect("the ends of the bars", [[e for e, _ in ends] for _, ends, _ in rows],
           [[26], [32751], [53, 453, 65519], [353, 65519], [2974, 91607, 10 ** 7], [5243, 10 ** 7]])
    fills = {"3": "none", "4": BG2}
    y = 76
    for name, ends, marks in rows:
        body.append(text(x0 - 12, y + 16, name, "end", size=12))
        start = x0
        for stop, d in ends:
            stop_x = at(stop)
            hue = {"3": TEXT3, "4": GREEN}.get(d[0], CYAN)
            m, half = (start + stop_x) / 2, 3.4 * len(d) + 4
            for n, _ in marks:
                if abs(at(n) - m) < half:
                    m = at(n) + math.copysign(half, m - at(n))
            body += [rect(start, y, stop_x - start, 24, fill=fills.get(d, BG2), stroke=hue,
                          width=1 if d == "3" else 1.8),
                     text(m, y + 16, d, "middle", size=11, fill=hue, weight_="600")]
            start = stop_x
        for n, label in marks:
            x = at(n)
            body += [line(x, y - 4, x, y + 28, ORANGE, 2),
                     text(x, y + 40, label, "middle" if x > x0 + 30 else "start", size=10, fill=ORANGE)]
        y += 56
    base = y - 6
    body.append(line(x0, base, x1, base, "currentColor", 1.2))
    for e in range(1, 7):
        x = at(10 ** e)
        body += [line(x, base, x, base + 5, "currentColor", 1.2),
                 text(x, base + 20, f"{10 ** e:,}", "middle", size=11, fill=TEXT3)]
    body.append(caption(base + 42, "vertical marks are the lengths the formats use, and the numbers in the bars are distances"))
    return svg("Bars of Hamming distance against data length for the six generators of the chapter", base + 56, body, W)


def protection() -> str:
    guard = crc_left(SECTOR, CRC16_T10, 0, 0)
    expect("the guard of the sector", f"{guard:04X}", "4F10")
    body = heading("A sector of 520 bytes", "512 bytes of data and 8 of protection information, written for block 1000", W)
    body += [rect(40, 66, 480, 34, fill=BG2, stroke=GREEN, width=1.4),
             text(280, 88, "data: 00 01 02 ... FF, twice", "middle", mono=True),
             rect(520, 66, 120, 34, stroke=ORANGE, width=2), text(580, 88, "8 bytes", "middle"),
             line(520, 100, 70, 142, TEXT3, 0.9, "4 3"), line(640, 100, 610, 142, TEXT3, 0.9, "4 3")]
    fields = [(70, 135, "4F 10", ORANGE, "guard", "CRC-16 of the data", "a changed bit"),
              (205, 135, "00 00", TEXT3, "application tag", "free for the owner", "what the owner decides"),
              (340, 270, "00 00 03 E8", CYAN, "reference tag", "the low 32 bits of the address",
               "a block in the wrong place")]
    for x, w, value, hue, name, what, catches in fields:
        m = x + w / 2
        body += [rect(x, 142, w, 34, stroke=hue, width=2), text(m, 164, value, "middle", mono=True, size=14),
                 text(m, 198, name, "middle", weight_="600", fill=hue),
                 text(m, 216, what, "middle", size=11, fill=TEXT3)]
    body.append(line(70, 232, 610, 232, TEXT3, 0.8))
    body.append(text(40, 252, "catches", size=11, fill=TEXT3))
    for x, w, value, hue, name, what, catches in fields:
        if name != "application tag":
            body.append(text(x + w / 2 + (20 if name == "guard" else 0), 252, catches, "middle", size=11))
    return svg("The eight bytes of protection information that follow a sector", 270, body, W)


def blind() -> str:
    body = heading("Where a link check is blind", "the word is changed inside the switch, between two good links", W)
    boxes = [(40, 120, "source"), (280, 120, "switch"), (520, 120, "destination")]
    for x, w, name in boxes:
        body += [rect(x, 84, w, 76, stroke="currentColor", width=1.4),
                 text(x + w / 2, 104, name, "middle", weight_="600")]
    body += [text(100, 128, "C0 A8 64 01", "middle", mono=True, size=12),
             rect(296, 112, 88, 38, fill=BG2, stroke=RED, width=1.6),
             text(340, 128, "64 01", "middle", mono=True, size=12), text(340, 144, "to 01 64", "middle", mono=True,
                                                                        size=12, fill=RED),
             text(580, 128, "C0 A8 01 64", "middle", mono=True, size=12, fill=RED),
             line(163, 122, 276, 122, "currentColor", 1.6, arrow=True),
             line(403, 122, 516, 122, "currentColor", 1.6, arrow=True)]
    for x, first, second in ((160, "FCS made at source", "good at the switch"),
                             (400, "FCS made again", "good at the end")):
        body += [line(x + 4, 178, x + 116, 178, GREEN, 3),
                 text(x + 60, 196, first, "middle", size=11), text(x + 60, 212, second, "middle", size=11, fill=GREEN)]
    body.append(text(340, 178, "no check", "middle", size=11, fill=RED))
    body += [line(100, 240, 580, 240, CYAN, 3),
             text(340, 260, "end-to-end check: made once at the source, compared once at the destination", "middle", size=11),
             text(340, 277, "it fails, because the change lies inside its span", "middle", size=11, fill=CYAN)]
    return svg("Two link checks pass on either side of a switch that changes a word, and an end-to-end check fails",
               292, body, W)


def misplaced() -> str:
    body = heading("A good block in the wrong place", "the host asks for block 1000 and the drive returns block 1001", W)
    body += [text(100, 74, "host asks for", "middle", size=11, fill=TEXT3),
             rect(40, 84, 120, 34, stroke="currentColor", width=1.4), text(100, 106, "block 1000", "middle"),
             text(300, 74, "blocks on the drive", "middle", size=11, fill=TEXT3)]
    for i, (n, tag) in enumerate(((999, "3E7"), (1000, "3E8"), (1001, "3E9"))):
        y = 84 + 40 * i
        hot = n == 1001
        body += [rect(230, y, 140, 34, fill=BG2 if hot else "none", stroke=RED if hot else TEXT3,
                      width=1.8 if hot else 0.9),
                 text(300, y + 22, f"{n}, tag {tag}", "middle", mono=True, size=12)]
    body += [line(162, 101, 226, 141, TEXT3, 1.2, "4 3", True), text(166, 144, "meant", "middle", size=11, fill=TEXT3),
             line(372, 181, 436, 181, RED, 1.8, arrow=True),
             text(404, 172, "sent", "middle", size=11, fill=RED)]
    body += [rect(442, 84, 200, 130, stroke="currentColor", width=1.4), text(542, 104, "checks at the host", "middle",
                                                                          weight_="600"),
             text(456, 130, "guard of the data", size=11), text(630, 130, "agrees", "end", size=11, fill=GREEN),
             text(456, 156, "tag expected", size=11), text(630, 156, "000003E8", "end", mono=True, size=11),
             text(456, 176, "tag received", size=11), text(630, 176, "000003E9", "end", mono=True, size=11, fill=RED),
             text(542, 202, "rejected", "middle", weight_="600", fill=RED)]
    body.append(caption(240, "the guard was made for the data it travels with, so only the tag shows the error"))
    return svg("A read of block 1000 returns block 1001, whose guard agrees and whose reference tag does not", 254, body, W)


CHARTS = {
    "fig-56-1-what-each-check-covers.svg": coverage,
    "fig-56-2-fcs-on-the-wire.svg": fcs_order,
    "fig-56-3-usb-token.svg": usb_token,
    "fig-56-4-pcie-replay.svg": replay,
    "fig-56-5-distance-at-real-lengths.svg": distances,
    "fig-56-6-protection-information.svg": protection,
    "fig-56-7-where-the-check-is-blind.svg": blind,
    "fig-56-8-misplaced-block.svg": misplaced,
}


def main() -> None:
    ap = argparse.ArgumentParser(description="Write the figures of chapter 56 as SVG files.")
    ap.add_argument("--out", default=default_out(), help="folder to write them into")
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as f:
            f.write(draw())
        print(f"wrote {os.path.join(out, name)}")


if __name__ == "__main__":
    main()
