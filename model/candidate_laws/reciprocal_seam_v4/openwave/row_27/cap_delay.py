"""Conditional clock readout on the singlet angular apparatus."""

import json
from math import comb
from pathlib import Path

from flint import arb, ctx

OUT = Path(__file__).with_suffix(".json")
BRACKET = ("1.22965082126", "1.22965082128")
# Columns correspond to d = 1,2,3,4. The alternating sector has d = 1.
ROWS = ((1, 2, 3, 4), (1, 4, 3, 0))
BLANK = (4, 10, 9, 4)


def gaps(values):
    return [
        sum(w * (v - values[0]) for v, w in zip(values, row, strict=True)) / sum(row)
        for row in ROWS
    ]


def primitive(k, x, reverse):
    """Integral of asinh(k sqrt(x)) against d*s^(d-1) dx from 0 to x."""
    if x == 0:
        return [arb(0)] * 4
    b = k * x.sqrt()
    h = b.asinh()
    j = h / b
    powers = []
    for n in range(1, 5):
        j = ((1 + b * b).sqrt() - (2 * n - 1) * j) / (2 * n * b * b)
        powers.append(x**n * (h - b * j) / n)
    if reverse:
        return [
            d * sum((-1) ** i * comb(d - 1, i) * powers[i] for i in range(d))
            for d in range(1, 5)
        ]
    return [d * y for d, y in enumerate(powers, 1)]


def blank(k, reverse):
    """Three conditional mean clocks on thirds in x, in units 2 L q."""
    endpoints = []
    for i in range(4):
        x = arb(i) / 3
        s = 1 - x if reverse else x
        mass = sum(w * (1 - s**d if reverse else s**d) for d, w in enumerate(BLANK, 1))
        moment = sum(
            w * v for w, v in zip(BLANK, primitive(k, x, reverse), strict=True)
        )
        endpoints.append((mass, moment))
    return [(b - a) / (n - m) for (m, a), (n, b) in zip(endpoints, endpoints[1:])]


def aligned(k, reverse):
    """Uninverted twelve-direction clock, or its linear limit for k=0."""
    z = (1 - 1 / arb(5).sqrt()) / 2
    values = [arb(0)] * 4
    for s, count in zip((arb(0), z, 1 - z, arb(1)), (1, 5, 5, 1), strict=True):
        t = (1 - s if reverse else s).sqrt()
        delay = (k * t).asinh() if k else t
        for d in range(1, 5):
            values[d - 1] += count * d * s ** (d - 1) * delay / 12
    return gaps(values)


def ratio(pair):
    return pair[0] / pair[1]


def panel(k, reverse):
    values = primitive(k, arb(1), reverse)
    s, m = gaps(values)
    t = blank(k, reverse)
    span = t[2] - t[0]
    return dict(
        by_dimension=list(map(float, values)),
        blank_thirds=list(map(float, t)),
        blank_fraction=float((t[1] - t[0]) / span),
        gap_ratio=float(s / m),
        aligned_gap_ratio=float(ratio(aligned(k, reverse))),
        drives_in_spans=[
            float(y / span / 6000)
            for y in ((5 * s - 4 * m) / 3, (-20 * s + 40 * m) / 9)
        ],
    )


def report():
    with ctx.workprec(192):
        logs = [arb(d).log() for d in range(1, 5)]
        target = ratio(gaps(logs))
        lo, hi = map(arb, BRACKET)
        for k, sign in ((lo, -1), (hi, 1)):
            assert sign * (ratio(gaps(primitive(k, arb(1), True))) - target) > 0
        k = (lo + hi) / 2
        means = primitive(k, arb(1), True)
        gain = gaps(logs)[1] / gaps(means)[1]
        return dict(
            kind="Conditional de Sitter echo, no measured optical input",
            target=float(target),
            aligned_flat=[float(ratio(aligned(0, rev))) for rev in (False, True)],
            reverse_k_bracket=list(BRACKET),
            radius_over_horizon=float(k / (1 + k * k).sqrt()),
            reverse=panel(k, True),
            direct=panel(k, False),
            reverse_half_radius=panel(1 / arb(3).sqrt(), True),
            inferred_score_per_unit_clock=float(gain),
            dimension_residuals=[
                float(gain * (v - means[0]) - z)
                for v, z in zip(means, logs, strict=True)
            ],
        )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
