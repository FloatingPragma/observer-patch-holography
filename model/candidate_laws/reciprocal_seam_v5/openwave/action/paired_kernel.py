"""One- and two-tag endpoint returns on an isolated four-home World path."""

import json
from itertools import pairwise
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics
from ..world import stress
from . import feedback, strict_price

OUT = Path(__file__).with_suffix(".json")
LINE = (790, 1113, 1118, 1119)
EDGES = ((1, 2), (0, 1), (2, 3))
BRANCHES = (
    ((790, 796),),
    ((1113, 1115), (1115, 1112), (1115, 1114)),
    ((1118, 1106), (1106, 1107), (1107, 1104), (1107, 1105), (1106, 785), (785, 787)),
    ((1119, 1117),),
)
CODES = ("51", "15", "21", "12", "52", "25", "22", "55")
SCALES = (0.2, 0.75)
CAP = 50


def registration():
    names, _, rows = stress.panel()
    rank = {frozenset(k - stress.BASE for k in r["owners"]): r["depth"] for r in rows}
    depths = [rank[frozenset(e)] for e in pairwise(LINE)]
    assert depths == [7, 6, 19]
    assert sorted([*LINE, *(b for arm in BRANCHES for _, b in arm)]) == names
    assert all(frozenset(e) in rank for arm in BRANCHES for e in arm)
    return {
        "manifest": stress.stream.PIN,
        "homes": [stress.BASE + h for h in LINE],
        "depths": depths,
        "parked": BRANCHES,
    }


def setup(code):
    """Label 1 is the background. Supply all 15 label placements before release."""
    left, right = map(int, code)
    labels = (left, 1, 1, right)
    k = code.count("5")
    parked = (
        (1 if left == 2 else 2,),
        ("544", "511", "144")[k],
        ("551114", "511444", "511114")[k],
        (1 if right == 2 else 2,),
    )
    parked = [tuple(map(int, arm)) for arm in parked]
    assert sorted([*labels, *(x for arm in parked for x in arm)]) == (
        [1] * 7 + [2] * 2 + [4] * 3 + [5] * 3
    )
    n = [sum(dynamics.Q[i] for i in arm) for arm in parked]
    flux = np.cumsum([dynamics.Q[t] + q for t, q in zip(labels, n, strict=True)])
    assert flux[-1] == 0
    fields = tuple(int(flux[i]) for i, _ in EDGES)
    start = dynamics.primary(labels, EDGES, fields)
    (((word, links, tape), z),) = start.items()
    assert z == 1 and (word, links) == (labels, fields)
    assert all(r[2:] == (1, 1, None) for r in tape)
    sec = dynamics.Sector(EDGES, dict(enumerate(word)), links)
    assert list(-np.array(sec.exterior)) == n and sec.layers == ((0,), (1, 2))
    return start, sec, parked


def run(code):
    _, sec, parked = setup(code)
    centre, wings = (expm(-1j * sec._generator(layer)) for layer in sec.layers)
    evolution = wings @ centre
    counts = np.array([int(w[0] != 1) + int(w[3] != 1) for w in sec.words])
    # Fresh terminal copies at 2, 3, 4 and two independently chosen later ages.
    v = sec.launch()
    bins = []
    for n in range(CAP + 6):
        if n >= 2:
            bins.append(np.bincount(counts, abs(v) ** 2, minlength=3))
        v = evolution @ v
    windows = []
    for z in SCALES:
        weights = (1 - z) * z ** np.arange(CAP + 1)
        weights[-1] = z**CAP
        windows.append(weights @ np.array(bins[3:]))
    return {
        "parked": parked,
        "fields": sec.fluxes[0],
        "bins": np.vstack([bins[:3], windows]).tolist(),
    }


def scores(arms):
    """Two tags give signed end occupancy. One tag gives total end occupancy."""
    e = {key: np.array(arm["bins"]) @ [0, 1, 2] for key, arm in arms.items()}
    return (e["55"] - 1, e["52"] + e["25"] - e["51"] - e["15"] - 1, e["22"] - 1)


def recover(s, one):
    """Choose the unobservable conjugation by taking Im(a) negative."""
    p, u, m = 2 * one, -s[0], s[1]
    v = -sqrt(1 - p - u * u)
    r = (p * (u * u - v * v - s[2]) - u * (p * p - 2 * m * m)) / (2 * v * m)
    a, b = complex(u, v), complex(r, m)
    return a, b, -a.conjugate() * b / p


def predict(kernel, z):
    """Sum the resolvent from stop five to avoid subtracting early responses."""
    a, m, c = kernel
    s, u, h = 1, 0, 0
    for _ in range(5):
        s, u, h = u, a * s + h, m * s + c * h
    t = 1j * z
    k = a + t * m / (1 - t * c)
    tail = (s + t * u + t * t * h / (1 - t * c)) / (1 - t * t * k)
    return -(1 - z) * tail.imag


def inverse(z, s, late):
    q = (1 - z) * (s[0] + z * s[1] + z * z * s[2]) + z**3 * late
    return -q / (1 - z + z * z * q)


def report():
    record = registration()
    arms = {code: run(code) for code in CODES}
    charged, reference, control = scores(arms)
    np.testing.assert_allclose(reference, control, rtol=0, atol=2e-12)
    kernel = recover(charged, arms["55"]["bins"][0][1])
    rates = json.loads(strict_price.OUT.read_bytes())["calibration"]
    g, chi = strict_price.decode(rates["sharp"], rates["strict"])
    early = feedback.forecast(g, 16 * chi)
    rival = feedback.forecast(g, 16 * chi, False)
    checks = []
    for i, z in enumerate(SCALES, 3):
        h = inverse(z, charged, charged[i])
        blank = inverse(z, reference, reference[i])
        checks.append(
            {
                "continue": z,
                "charged": float(h),
                "subtracted_reference": float(blank),
                "difference": float(h - blank),
                "held": float(charged[i]),
                "forecast": predict(kernel, z),
                "electric": predict(early, z),
                "skip_idle": predict(rival, z),
            }
        )
    return {
        **record,
        "arms": arms,
        "cap": CAP,
        "kernel": [[x.real, x.imag] for x in kernel],
        "scales": checks,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
