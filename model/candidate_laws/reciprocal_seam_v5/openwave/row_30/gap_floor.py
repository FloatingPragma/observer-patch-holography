"""Read the detuning without a field-dependent phase ramp on the v5 World guide."""

import json
from math import asin, cos, hypot, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import wave

OUT = Path(__file__).with_suffix(".json")
MENU = ((4, 1, 0), (5, 4, -1), (5, 4, 0), (5, 1, -2), (5, 1, -1))


def guide(reg, tag, other, f):
    """Extend the registered two-chord balance to a general single-label contrast."""
    ids = [sorted(wave.PATH).index(h) for h in wave.PATH]
    order = sorted(range(11), key=reg["depths"].__getitem__)
    edges = [(ids[j], ids[j + 1]) for j in order]
    labels = dict.fromkeys(ids, other)
    labels[ids[0]] = tag
    bg = wave.v.Q[other]
    q = bg - wave.v.Q[tag]
    field = [f if j % 2 == 0 else -q - f for j in range(11)]
    field[0] = 3 * bg + q + 4 * f
    sector = wave.v.Sector(edges, labels, [field[j] for j in order])
    exterior = [int(sector.exterior[i]) for i in ids]
    assert exterior[0] == -exterior[5] - exterior[9]
    assert [sorted(order[t] for t in layer) for layer in sector.layers] == [
        [0, 4, 8],
        [1, 3, 5, 7, 9],
        [2, 6, 10],
    ]
    tape = None
    for word, links in zip(sector.words, sector.fluxes, strict=True):
        [((z, e, u), mass)] = wave.v.primary(word, edges, links).items()
        assert (z, e, mass) == (word, links, 1)
        assert tape is None or u == tape
        tape = u
    perm = np.argsort([ids.index(word.index(tag)) for word in sector.words])
    a, b, c = (
        expm(-1j * sector._generator(t))[np.ix_(perm, perm)] for t in sector.layers
    )
    return q, exterior, a @ c @ b


def observe(turn):
    """Same count-1 plane for each setting. A real sign on alternating even homes."""
    x = (-1.0) ** np.arange(6) / sqrt(6)
    return {
        "sharp4": float(abs(turn[6, 6]) ** 2),
        "odd4": float(abs(turn[7, ::2] @ x) ** 2),
        "odd7": float(abs((turn @ turn)[7, ::2] @ x) ** 2),
        "copied4": float((abs(turn[7, ::2] * x) ** 2).sum()),
    }


def decode(sharp4, odd4):
    p = 1 - sqrt(sharp4)
    r = sqrt(1.5 * odd4) / p
    s = asin(sqrt(p) * hypot(1, r))
    g = s / hypot(1, r)
    d = g * r
    re, im = cos(s), d * sin(s) / s
    h = (re**2 - im**2) * cos(d) - 2 * re * im * sin(d)
    return {
        "hop": p,
        "exchange": g,
        "abs_d": d,
        "gap": 2 * asin(re * sin(d / 2) + im * cos(d / 2)),
        "forecast7": 16 * p / 6 * (h * im + p * (im * cos(d) + re * sin(d))) ** 2,
    }


def report():
    reg = wave.registration()
    rows = []
    for mark, bg, f in MENU:
        q, exterior, turn = guide(reg, mark, bg, f)
        prices = observe(turn)
        rows.append(
            {
                "tag": mark,
                "other": bg,
                "contrast": q,
                "field": f,
                "exterior": exterior,
                "rates": prices,
                "inferred": decode(prices["sharp4"], prices["odd4"]),
            }
        )
    return {
        "manifest_sha256": reg["manifest_sha256"],
        "receivers": reg["homes"][6:8],
        "rows": rows,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
