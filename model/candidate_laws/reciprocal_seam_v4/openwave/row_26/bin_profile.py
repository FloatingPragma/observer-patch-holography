"""Recover both conserved-profile components from two scores on one panel."""

from fractions import Fraction as Fr
import json
from math import comb, lcm, prod
from pathlib import Path

import numpy as np

from . import blind_bins as blind

ex = blind.ex
h = ex.h
n = h.n
OUT = Path(__file__).with_suffix(".json")


def infer(s, t):
    return 16 * (87 * s + 18 * t) / 3681, 16 * (161 * s - 9 * t) / 3681


def scores():
    words = h.panel()
    cls = np.stack([words[list(g)].sum(axis=0) for g in ex.BINS])
    _, e = blind.panel()
    s = cls[1] + 2 * (cls[2] + cls[3])
    t = e[0] - e[1]
    c, b = n.P[2], n.P[1]
    assert h.c.exact_rows(
        [32 * s - 9 * n.Q, 16 * t - 161 * c + 87 * b, n.Q - 2 * c - 4 * b]
    ).is_zero()
    return s, t, e[1] + 2 * (e[2] + e[3])


def directions():
    """Use integer numerators so all response contractions stay exact."""
    data = json.loads(h.c.INPUTS.read_text())["directions"]
    d = h.c.launch_directions()
    den = lcm(*(data[k]["denominator"] for k in ("F", "W")))
    v, u = blind.regional_null.directions()
    vectors = [np.rint(den * d[k]) for k in ("F", "R")] + [den * v, den * u]
    for a in vectors:
        assert np.linalg.norm(a) < den * 4096 / 20
    return n.flat(vectors, 1).transpose(), den


def measures(rows):
    d, den = directions()
    return [
        [Fr(int(i), den * 1024) for i in r] for r in (n.flat(rows, 1024) * d).tolist()
    ]


def class_differences():
    """Equal projected rows give one answer per aggregate score allocation."""
    raw = measures(h.panel())
    counts = {}
    for keys, zero, high, gain in ex.allocations():
        assert gain == Fr(9, 32)
        assert all(all(raw[i] == raw[g[0]] for i in g) for g in keys)
        delta = sum(m * (raw[g[0]][0] - raw[g[0]][1]) for g, m in zip(keys, zero))
        assert delta
        counts[str(delta)] = prod(
            comb(len(g), m) * comb(len(g) - m, t)
            for g, m, t in zip(keys, zero, high, strict=True)
        )
    assert sum(counts.values()) == 10080
    return counts


def held(arm, c, b):
    """Previously simulated raw crossing frequencies on independent copies."""
    archive = json.loads(h.c.OUT.read_text())
    expected = (c - b, c - b, b - 2 * c, b)
    residuals = []
    for row in archive["samples"]:
        if row["arm"] == arm:
            low, high = row["panels"]
            residuals.extend(
                abs(Fr(high[i] - low[i], archive["copies_per_panel"]) - z)
                for i, z in enumerate(expected)
            )
    assert len(residuals) == 16
    assert max(residuals) < archive["simultaneous_99_error_per_difference"]
    return dict(prediction=list(map(str, expected)), max_error=str(max(residuals)))


def report():
    out = {}
    for name, (s, t, u) in zip(
        ("F", "R", "V0", "U"), zip(*measures(scores())), strict=True
    ):
        c, b = infer(s, t)
        rec = dict(S=str(s), T=str(t), c=str(c), b=str(b), marginal_E_bits=str(u))
        if name in ("F", "R"):
            rec["crossing"] = held(name, c / 2048, b / 2048)
        out[name] = rec
    return dict(
        manifest=json.loads(h.c.INPUTS.read_text())["manifest"],
        per_unit=out,
        class0_F_minus_R=class_differences(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
