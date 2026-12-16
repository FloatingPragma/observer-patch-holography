"""Stationary two-order probabilities before releasing the field on the BK/DL trials."""

from fractions import Fraction as F
from functools import lru_cache
import json
from math import asinh, hypot, log, sin
from pathlib import Path

import numpy as np

from . import free_return as fr

OUT = Path(__file__).with_suffix(".json")
AGES = (0, 2, 4, 6)


@lru_cache(maxsize=3)
def _inputs(t):
    p, (e, _) = fr.launch(t)
    return p, e


def contact(t, index):
    p, e = _inputs(t)
    homes = p.faces["homes"]
    labels = {homes[x]: k for x, k in zip(fr.pw.ORDER, fr.TYPES, strict=True)}
    a, b = p.pairs[index]
    return fr.pw.Sector([(a, b)], {a: labels[a], b: labels[b]}, [int(e[a, b])])


def rates(model, n):
    v = model.evolve(n)
    x = np.vdot(v, v[model.swaps[0]]).real
    return float(abs(v[1]) ** 2), float((1 - x) / 2)


def calibrate():
    measured = json.loads(fr.pw.blind_gap.OUT.read_text())["measured"]
    g = fr.pw.blind_gap.decode(measured[0][:2], measured[1][:2])["exchange"]
    m = contact(1, 0)
    p2, p4 = [rates(m, n)[0] for n in (2, 4)]
    q = 2 - p4 / p2
    weights = np.array([1, 1 + q, 1 + q, 1]) / (4 + 2 * q)
    return g, p2, p4, weights


def decode(g, p, o):
    r = (0.5 - o) / p
    w = g * hypot(1, r)
    low = (1 + r / hypot(1, r)) / 2
    hop = (g * sin(w) / w) ** 2
    return dict(
        r=r,
        low=low,
        log_odds=2 * asinh(r),
        entropy=-low * log(low) - (1 - low) * log(1 - low),
        work=g * r,
        first=[hop, 0.5 - r * hop],
    )


def report():
    g, p2, p4, weights = calibrate()
    receipt = json.loads(fr.OUT.read_text())
    panels = []
    for case in receipt["cases"]:
        t = case["t"]
        rows = {}
        for i, name in enumerate(fr.pw.PAIRS):
            m = contact(t, i)
            p, o = map(float, weights @ np.array([rates(m, n) for n in AGES]))
            row = decode(g, p, o)
            assert np.allclose(row["first"], case["early"][i][:2], rtol=0, atol=1e-12)
            rows[name] = dict(pooled=[p, o], **row)
        assert abs(sum(v["work"] for v in rows.values()) - F(case["work"])) < 1e-12
        panels.append(dict(t=t, field_work=case["work"], **rows))
    ref = panels[-1]["BK"]
    p0, o0 = ref["pooled"]
    L = log((1 - o0) / o0)
    r0 = ref["r"]
    for panel in panels:
        p, o = panel["BK"]["pooled"]
        panel["odd_slope"] = L * (o - o0)
        panel["full_slope"] = (
            ref["log_odds"] * ((o - o0) + r0 * (p - p0)) / hypot(1, r0)
        )
        panel["odd_work_prediction"] = (
            ref["work"] - 2 * g * (1 + r0 * r0) * panel["odd_slope"] / L
        )
    return dict(
        exchange=g,
        p2=p2,
        p4=p4,
        ages=list(AGES),
        weights=weights.tolist(),
        cases=panels,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
