"""Terminal charge after a native strict birth, at several temporal resolutions."""

import json
from math import cos, hypot, sin
from pathlib import Path

from ... import dynamics as law
from ..row_04 import pair_sites, pair_window, wait_clock

FILE = Path(__file__).with_suffix(".json")
EDGE = ((0, 1),)
BLOCKS = (1, 103, 257)
LAST = 64
WEIGHTS = (0.25, 0.5, 0.75)


def registration():
    sites = pair_sites.cases()
    site = min(
        (
            c
            for c in sites
            if c["charges"] == [0, -3]
            and c["homes"] == sorted(c["homes"])
            and c["bothIsolated"]
        ),
        key=lambda c: c["homes"],
    )
    assert site["flux"] == 0
    (row,) = [r for r in pair_window.samples() if r[:2] == site["homes"]]
    assert row[2:4] == site["charges"]
    return site, [hits / pair_window.N for hits in row[4:]]


def rate(strict, n, *, bias=0, copy=None):
    """Ask whether the smaller name has the lower charge. No filtering."""
    state = law.primary((0, 6) if strict else (4, 5), EDGE, (bias,))
    if copy is not None:
        state = law.release(state, EDGE, copy)
        state = {(w, f, t + (w[0],)): a for (w, f, t), a in state.items()}
        n -= copy
    final = law.distribution(law.release(state, EDGE, n))
    assert all(f[0] == bias + law.Q[w[0]] for w, f in final)
    return float(sum(p for (w, _), p in final.items() if w[0] == 5))


def read(n, **kwargs):
    return [rate(arm, n, **kwargs) for arm in (False, True)]


def axis(first, second):
    """No time or frequency lift required. Same two-order turn repeated twice."""
    p, a = first
    y, b = second
    c = y / (2 * p) - 1
    ys = y * (a - 0.5) / p - (b - 0.5)
    ny2 = ys**2 / (1 - c**2)
    nx2 = 2 * p / (1 - c) - ny2
    xz = (2 * (a - 0.5) - ys) / (1 - c)
    nz2 = 1 - 2 * p / (1 - c)
    return 2 * xz / (9 * nx2), ny2, xz**2 - nx2 * nz2


def predicted(g, d, n):
    w = hypot(g, d)
    p = (g * sin(n * w) / w) ** 2
    return [p, 0.5 + d / g * p]


def transform(g, d, z):
    w = hypot(g, d)
    c = cos(2 * w)
    p = (g / w) ** 2 / 2 * z * (1 + z) * (1 - c) / (1 - 2 * c * z + z**2)
    return p, d / g * p


def report():
    site, bank = registration()
    field, triple = next(wait_clock.read())
    assert field == 0
    g, d, _ = wait_clock.decode(*triple)
    blocks = []
    for n in BLOCKS:
        first, second = read(n), read(2 * n)
        ratio, _, _ = axis(first, second)
        blocks.append(
            {
                "n": n,
                "first": first,
                "second": second,
                "predicted": predicted(g, d, n),
                "ratio": ratio,
                "copied_midway": read(2 * n, copy=n),
                "field_reversed": read(n, bias=3),
            }
        )
    # A random stopping time on independent trials. Put the entire tail at LAST.
    series = [read(n) for n in range(LAST + 1)]
    windows = []
    for z in WEIGHTS:
        weights = [(1 - z) * z**k for k in range(LAST)] + [z**LAST]
        p, b = [
            sum(t * (row[i] - i / 2) for t, row in zip(weights, series, strict=True))
            for i in range(2)
        ]
        windows.append(
            {
                "z": z,
                "sharp": p,
                "excess": b,
                "ratio": 2 * b / (9 * p),
                "limit": transform(g, d, z),
            }
        )
    return {
        "manifest": pair_sites.read()["manifest"],
        "homes": site["homes"],
        "times": site["times"],
        "guide": [g, d],
        "sharp_bank": bank,
        "blocks": blocks,
        "interrupted257": read(257, copy=1),
        "last": LAST,
        "windows": windows,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
