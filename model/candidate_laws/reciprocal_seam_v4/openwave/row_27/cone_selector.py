"""A gated H8 echo survey with opposed report pairs or a blank-matched selector."""

import json
from pathlib import Path

import numpy as np
import sympy as sp

from ..row_26 import angular_caps as caps
from . import angular_triangle as chart
from . import face_scale

OUT = Path(__file__).with_suffix(".json")
PORTS = ("P2", "V3", "P8", "R10")
CHANGE = caps.u.STRENGTH * sp.Matrix([[113, -75]]) * caps.UNIT / 188


def ports():
    """H8 sends. P2 = C-X, V3 = U-X. Check P8 and R10 on the same chart."""
    bank, weight, lap = chart.d.field()[0]
    short, _, _, read = chart.chart()
    h, v, p = (short[:, i] for i in range(3))
    assert h == bank[:, 0] and p == bank[:, 2]
    addresses = [(chart.P, 2), (chart.V, 3), (chart.P, 8), chart.d.a.PORTS[3]]
    assert all(read(a)[i][1] for a, i in addresses)
    return sp.Matrix.hstack(h, v - h, v, p, bank[:, 3]), weight, lap, addresses


def fronts():
    taps, weight, lap, addresses = ports()
    step = 2 * sp.eye(lap.rows) - weight * lap / 3
    one = weight * taps
    two = step * one
    response = [taps.T * t for t in (one, two, step * two - one)]
    assert all(row == row.T for row in response)
    result = {}
    for i, (name, pair) in enumerate(zip(PORTS, addresses, strict=True), 1):
        k, y = next((j, row[0, i]) for j, row in enumerate(response, 1) if row[0, i])
        result[name] = dict(
            port=list(pair), leg=k, tap=str(y), back=2 * k, echo=str(y**2)
        )
    return result


def opposite(sign=1):
    """Conditional on any first direction, the dot product has sign -sign."""
    a = (1 + sign / sp.sqrt(3)) / 2
    return caps.SPLIT * sp.Matrix([d * a ** (d - 1) / 2 for d in range(1, 5)])


def report():
    links = fronts()
    spacing = 2
    arrivals = [t + links["P8"]["leg"] for t in (1, 1 + spacing)]

    def fraction(wait=0):
        accepted = sum(
            t["back"] + (wait if name == "V3" else 0) <= 1.5 * spacing
            for name, t in links.items()
        )
        return sp.Rational(accepted, len(links))

    assert fraction() == sp.Rational(1, 2)
    sign_sum = sp.simplify(opposite() + opposite(-1))
    assert (CHANGE * caps.SPLIT * caps.W)[0] == 0
    blank = sp.simplify((caps.BASE * opposite())[0])
    shift = sp.simplify((CHANGE * opposite())[0])
    control = opposite() / (2 * blank)
    # Order-averaged IG,GH,HV. A fresh trial per choice, including the blank.
    vacancy = face_scale.channel()
    trial0 = vacancy * np.array(caps.BASE, float).ravel()
    z = trial0 @ np.array(opposite(), float).ravel() / trial0.sum(axis=1)
    coefficient = float(shift) / (z[2] - z[0])

    def trial(dp):
        p = np.array(caps.BASE + dp, float).ravel()
        law = vacancy * p
        bins = law.sum(axis=1)
        selected = law @ np.array(control, float).ravel()
        return dict(
            vacancy=bins.round(12).tolist(),
            balanced=float(fraction() * ((caps.BASE + dp) * sign_sum)[0]),
            sign_gate=round(float(selected.sum()), 12),
            sign_given_vacancy=(selected / bins).round(12).tolist(),
        )

    return dict(
        release=caps.n.reg.RELEASE,
        manifest_sha256=caps.n.reg.DIGEST,
        scope="Stopped charges, supplied direction panels. First signed responses in continuing writes.",
        receipts_H8=arrivals,
        mirrors=links,
        vacancy_order="IGHV",
        opposite_given_vacancy_blank=z.round(12).tolist(),
        coefficient_H_minus_I=round(coefficient, 12),
        balanced_uncorrected_V3_wait_two=float(fraction(2)),
        opposite_blank=str(blank),
        opposite_change=str(shift),
        sign_gate_fractional_change=float(shift / blank),
        blank=trial(0 * CHANGE),
        plus=trial(CHANGE),
        minus=trial(-CHANGE),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
