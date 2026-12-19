"""Render the measured source-query comparison matrix from dimension.json.

Run this file to write patterns.svg. Pass --check for a read-only replay.
"""

import argparse
import json
from itertools import combinations
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).parent
LETTERS = "ABCDE"
INK = "#112e42"
DIM = "#466175"
UP = "#06675f"
DOWN = "#9a4219"
W, H = 1040, 925


def matrix(data):
    events, future = data["events"], data["future"]
    xyz = data["chart"]["tx_yz"]
    if not (
        len(events) == len(future) == len(xyz) == 37
        and len({(t, h) for t, h, _ in events}) == 37
        and all(s in (-1, 1) for _, _, s in events)
    ):
        raise ValueError("expected 37 distinct signed events")
    # Check direction against every exact signed interval. The matrix
    # itself uses the recorded future lists, never fitted distances.
    pairs = ordered = 0
    for i, j in combinations(range(37), 2):
        dt, *dr = [x - y for x, y in zip(xyz[j], xyz[i], strict=True)]
        v = dt * dt - sum(x * x for x in dr)
        if (
            not v
            or (j in future[i]) != (v > 0 and dt > 0)
            or (i in future[j]) != (v > 0 and dt < 0)
        ):
            raise ValueError(f"order mismatch on {i}, {j}")
        pairs += 1
        ordered += v > 0
    if (pairs, ordered) != (data["pairs"], data["comparable"]):
        raise ValueError("pair totals disagree")
    rows = []
    for i in range(5, 37):
        row = [1 if j in future[i] else -1 if i in future[j] else 0 for j in range(5)]
        if sum(1 << j for j, v in enumerate(row) if v) != i - 5:
            raise ValueError("wrong pattern or missing subset")
        rows.append(row)
    return events, rows


def render(data):
    events, rows = matrix(data)
    svg = ET.Element(
        "svg",
        xmlns="http://www.w3.org/2000/svg",
        width=str(W),
        height=str(H),
        viewBox=f"0 0 {W} {H}",
        role="img",
        **{"aria-labelledby": "title desc"},
    )

    def add(tag, root=svg, **args):
        return ET.SubElement(
            root, tag, {k.replace("_", "-"): str(v) for k, v in args.items()}
        )

    add(
        "title", id="title"
    ).text = "Five source readings and all 32 comparability patterns"
    add("desc", id="desc").text = (
        "Rows Q00 to Q31 are signed query events. Columns A to E are sources. "
        "An up arrow means the query can reach the source through ordered contacts. "
        "A down arrow means the source can reach the query. A dot means neither."
    )
    add(
        "style"
    ).text = "text{font-family:'Helvetica Neue',Arial,sans-serif;font-variant-numeric:tabular-nums}"

    def text(
        x, y, s, size=16, color=INK, weight=400, anchor="start", spacing=0, root=svg
    ):
        add(
            "text",
            root,
            x=x,
            y=y,
            fill=color,
            font_size=size,
            font_weight=weight,
            text_anchor=anchor,
            letter_spacing=spacing,
        ).text = str(s)

    def rect(x, y, w, h, color, r=0, root=svg):
        add("rect", root, x=x, y=y, width=w, height=h, fill=color, rx=r)

    def sign(value):
        return "+" if value == 1 else "−"

    def mark(g, x, y, value):
        if value == 0:
            add("circle", g, cx=x, cy=y, r=3.1, fill="#a7b9c6")
            return
        rect(x - 20, y - 13, 40, 26, UP if value == 1 else DOWN, 5, g)
        add(
            "path",
            g,
            d=f"M{x} {y + 7 * value}v{-14 * value}m-6 {6 * value}l6 {-6 * value} 6 {6 * value}",
            stroke="#ffffff",
            stroke_width=2.45,
            fill="none",
            stroke_linecap="round",
            stroke_linejoin="round",
        )

    rect(0, 0, W, H, "#ffffff")
    text(32, 35, "CONTACT ORDER    /    37 SIGNED EVENTS", 14, UP, 700, spacing=1.5)
    text(W - 32, 35, "5 SOURCES    +    32 QUERIES", 14, DIM, 700, "end", 1.2)
    text(30, 81, "Five readings, all 32 comparison patterns", 36, INK, 700)
    text(
        32,
        113,
        "Every subset of the five sources occurs once among the selected queries, from none (Q00) to all five (Q31).",
        18,
        DIM,
    )
    rect(31, 136, 978, 75, INK, 9)
    t = events[0][0]
    if not all(event[0] == t for event in events[:5]):
        raise ValueError("not a shared source label")
    text(50, 167, f"Sources at write {t}", 19, "white", 700)
    text(50, 192, "Home and recorded sign", 15, "#d1e3ee")
    for j, (letter, (_, home, s)) in enumerate(zip(LETTERS, events[:5], strict=True)):
        x = 263 + j * 148
        rect(x, 151, 1, 44, "#476375")
        text(x + 17, 181, letter, 21, "#87e1d0", 700)
        text(x + 90, 181, home, 21, "white", 600, "end")
        text(x + 116, 181, sign(s), 22, "white", 700, "middle")
    for x, v, label in [
        (53, 1, "Query reaches source"),
        (369, -1, "Source reaches query"),
        (673, 0, "Neither reaches the other"),
    ]:
        mark(svg, x, 248, v)
        text(x + 30, 254, label, 18, INK, 500)
    for side in (0, 1):
        base = 32 + 499 * side
        rect(base, 284, 477, 44, "#e5eef3", 5)
        for x, caption in [(34, "Query"), (109, "Home"), (172, "Write"), (227, "Sign")]:
            text(base + x, 312, caption, 15, DIM, 700, "middle")
        for c, letter in enumerate(LETTERS):
            text(base + 274 + 45 * c, 313, letter, 19, INK, 700, "middle")
        for i in range(16):
            j = i + 16 * side
            when, home, answer = events[j + 5]
            row = rows[j]
            y = 346 + i * 32
            label = f"Q{j:02d}"
            g = add("g", id=label)
            before = ", ".join(k for k, v in zip(LETTERS, row) if v == 1) or "none"
            after = ", ".join(k for k, v in zip(LETTERS, row) if v == -1) or "none"
            add(
                "title", g
            ).text = f"{label}, home {home}, write {when}, sign {sign(answer)}. Reaches {before}. Reached by {after}."
            if i % 2 == 1:
                rect(base, y - 16, 477, 32, "#f1f6f9", 0, g)
            if i and i % 4 == 0:
                rect(base, y - 17, 477, 1, "#c8d6e0", 0, g)
            for x, value, w, color in [
                (34, label, 600, DIM),
                (109, home, 600, INK),
                (172, when, 400, INK),
                (227, sign(answer), 600, INK),
            ]:
                text(
                    base + x,
                    y + 6,
                    value,
                    20 if x == 227 else 17,
                    color,
                    w,
                    "middle",
                    root=g,
                )
            for c, v in enumerate(row):
                mark(g, base + 274 + 45 * c, y, v)
        rect(base + 250, 328, 1, 514, "#d2dfe6")
    rect(32, 860, 976, 1, "#c7d8df")
    text(
        32,
        888,
        "Read each arrow from earlier to later in the contact order.",
        17,
        INK,
        700,
    )
    text(
        32,
        911,
        "The signs are measured outcomes. The arrows show reachability, including paths through other events.",
        16,
        DIM,
    )
    ET.indent(svg)
    return ET.tostring(svg, encoding="utf-8", xml_declaration=True) + b"\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    output = render(json.loads((HERE / "dimension.json").read_bytes()))
    path = HERE / "patterns.svg"
    if args.check:
        if output != path.read_bytes():
            raise SystemExit("figure does not match the receipt")
    else:
        path.write_bytes(output)
