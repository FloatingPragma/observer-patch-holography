"""Draw the two local range tests with certified height bounds from six readings.

Use rational arithmetic throughout the enclosure. The diagram alone
chooses a positive normal, unit scale and camera projection.
"""

import json
from fractions import Fraction as Q
from itertools import combinations, product
from math import sqrt

from .registration import HERE

FILE = HERE / "echo_route.json"
ALLOW = Q(53, 10**6)
PAIRS = list(combinations(range(4), 2))
BANDS = {"PVXT": (Q(5252, 10000), Q(5263, 10000)), "VPWZ": (Q(0), Q(179, 10000))}


def geometry(squares):
    # In the basis of the three successive moves write [[a,d,e],[d,b,f],[e,f,c]].
    a, j, k, b, l, c = squares
    d = (j - a - b) / 2
    e = (k + b - j - l) / 2
    f = (l - b - c) / 2
    det = a * b - d * d
    assert a > 0 and det > 0
    u = (d * f - b * e) / det
    v = (d * e - a * f) / det
    return c + e * u + f * v, (u, v), (a, b, c, d, e, f)


def certify(record, route):
    raw = [Q(str(record["squares"][i][j])) for i, j in PAIRS]
    mid, (x, y), _ = geometry(raw)
    lows = []
    highs = []
    for signs in product((-1, 1), repeat=6):
        z = [v + sgn * ALLOW for v, sgn in zip(raw, signs, strict=True)]
        low, _, (a, b, c, d, e, f) = geometry(z)
        lows.append(low)
        highs.append(c + a * x * x + b * y * y + 2 * (d * x * y + e * x + f * y))
    l, h = BANDS[route]
    if l:
        assert l * l < min(lows)
    else:
        # An explicit planar answer within all six original frequency
        # bounds. Move three repeats the first move in the same sense.
        assert (
            max(
                abs(float(r) - v)
                for r, v in zip(
                    raw,
                    [1, 2 + 2 / sqrt(5), 5 + 4 / sqrt(5), 1, 2 + 2 / sqrt(5), 1],
                    strict=True,
                )
            )
            < 0.000052
        )
    assert max(highs) < h * h
    return min(lows), max(highs), mid


def drawing(record):
    _, _, (a, b, _, d, e, f) = geometry([record["squares"][i][j] for i, j in PAIRS])
    u = sqrt(a)
    v = d / u
    w = sqrt(b - v * v)
    s = e / u
    t = (f - v * s) / w
    return [(0, 0, 0), (u, 0, 0), (u + v, w, 0), (u + v + s, w + t, 0)]


def make():
    proof = json.loads(FILE.read_bytes())
    assert proof["squared_radius"] < float(ALLOW)
    rows = proof["surveys"]
    ink = "#173344"
    low = "#4c6471"
    page = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="552" viewBox="0 0 1060 552" role="img" aria-labelledby="title desc">',
        '<title id="title">How far did the charge move out of the plane?</title>',
        '<desc id="desc">From six measured ranges each, P and W place T between 0.5252 and 0.5263 steps from the plane through P, V and X. A second route V, P, W, Z fits in a plane.</desc>',
        '<rect width="1060" height="552" fill="#fffdf9"/>',
        '<g font-family="Helvetica Neue,Arial,sans-serif">',
    ]

    def text(x, y, word, size=17, color=ink, bold=400, anchor="start"):
        page.append(
            f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" fill="{color}" font-size="{size}" font-weight="{bold}">{word}</text>'
        )

    def points(q):
        return " ".join(f"{x:.2f},{y:.2f}" for x, y in q)

    def lines(z, color, width=2, dash=""):
        page.append(
            f'<polyline points="{points(z)}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round" stroke-linecap="round" {dash}/>'
        )

    def ring(x, y, colour, r=7):
        page.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{colour}" stroke="#fffdf9" stroke-width="2"/>'
        )

    text(34, 44, "How far did the charge move out of the plane?", 31, ink, 700)
    text(
        35,
        76,
        "Each receiver measured six ranges. The first three locations define the grid in each view.",
        20,
        low,
    )
    lines([(35, 97), (1025, 97)], "#c7d4d4", 1)
    lines([(530, 119), (530, 473)], "#d9dfdc", 1)
    for n, route in enumerate(BANDS):
        data = [s["routes"][route] for s in rows.values()]
        checks = [certify(item, route) for item in data]
        height = sqrt(max(0, float(checks[0][-1])))
        colour = ["#b3421c", "#066d68"][n]
        start = 35 + 525 * n

        def screen(x, y, z=0, start=start):
            s, c = 0.34, sqrt(1 - 0.34**2)
            return start + 48 + 144 * (c * x + s * y), 360 - 144 * (
                0.43 * (-s * x + c * y) + sqrt(1 - 0.43**2) * z
            )

        def surf(x, y, screen=screen):
            return screen(x, y)

        text(start, 133, " → ".join(route), 23, colour, 700)
        text(
            start,
            160,
            ["Three independent moves", "Three moves compatible with a plane"][n],
            18,
            low,
            500,
        )
        vertices = [
            surf(x, y)
            for x, y in [(-0.2, -0.25), (2.55, -0.25), (2.55, 1.85), (-0.2, 1.85)]
        ]
        page.append(
            f'<polygon points="{points(vertices)}" fill="#eef3f1" stroke="#c8d8d5"/>'
        )
        for u in [0, 0.5, 1, 1.5, 2, 2.5]:
            lines([surf(u, -0.25), surf(u, 1.85)], "#cedddb", 1)
        for v in [0, 0.5, 1, 1.5]:
            lines([surf(-0.2, v), surf(2.55, v)], "#cedddb", 1)
        pts = drawing(data[0])
        coords = [screen(*a) for a in pts]
        dx, dy = coords[-1]
        if not n:
            coords[-1] = screen(*pts[-1][:2], height)
            lines([coords[2], (dx, dy)], low, 1.6, 'stroke-dasharray="4 5"')
            lines([(dx, dy), coords[-1]], ink, 2.2, 'stroke-dasharray="4 5"')
            ring(dx, dy, ink, 4)
            text(dx - 13, dy - 23, "0.526", 17, ink, 600, "end")
        lines(coords, "#fffdf9", 10)
        lines(coords, colour, 5)
        offsets = [(-14, -15), (0, 29), (16, -10), (-3, -16) if not n else (17, 3)]
        for key, (x, y), (a, b) in zip(route, coords, offsets, strict=True):
            ring(x, y, colour)
            text(x + a, y + b, key, 19, ink, 700, "middle")
        text(
            start,
            465,
            [
                "Height between 0.5252 and 0.5263 steps",
                "Zero fits. Height below 0.0179 steps.",
            ][n],
            20,
            colour,
            600,
        )
    lines([(35, 491), (1025, 491)], "#c7d4d4", 1)
    text(
        35,
        526,
        "Both homes give these bounds. Distances fix the height but leave the choice of side open.",
        18,
        low,
    )
    return "\n".join([*page, "</g>", "</svg>"])


if __name__ == "__main__":
    print(make())
