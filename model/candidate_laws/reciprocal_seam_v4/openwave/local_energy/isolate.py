"""An experimentally distinct, conservative comparison on an enlarged patch."""

from math import sqrt
from pathlib import Path
import json
from hashlib import sha256

import numpy as np
import sympy as sp

from ...research.free_records.box import cli
from ...source import check_chart
from ..joint_field.vacuum import CHI, G
from .reach import matrices
from .patch import PATCH

FIVE = PATCH + ((14, 17), (34, 35), (74, 75))


def directions(chart, k):
    def vector(weights):
        v = sp.zeros(k.rows, 1)
        for pair, w in zip(FIVE, weights, strict=True):
            v[chart.index[pair]] = w
        return v

    a = vector([1, 0, 0, 0, 0])
    z = vector([0, 1, -1, 0, 0])
    d = vector([2, 10, -10, 4, -2]) / 15
    assert (k * (k * z - d)).is_zero_matrix
    return {"one_combination": (a, k * a), "five_seams": (z, d)}


def shots(c):
    """Unit excitation basis (10,0), (11,1), (13,1)."""
    s = sqrt(1 - c * c)
    z = c - 1j * s
    v = np.eye(3, dtype=complex)
    measured = np.eye(3)
    out = []
    for tip in (1, 2, 1, 2):
        other = 3 - tip
        h = v[0].copy()
        w = v[tip].copy()
        v[0] = np.cos(G) * h - 1j * np.sin(G) * w
        v[tip] = z * (np.cos(G) * w - 1j * np.sin(G) * h)
        v[other] *= z
        measured[[0, tip]] = measured[[0, tip]].mean(axis=0)
        p = np.abs(v) ** 2
        np.testing.assert_allclose(p.sum(axis=0), 1, atol=1e-14, rtol=0)
        out.append(
            dict(
                centre=p[0].tolist(),
                uniform=float(p[0, 0] / 3),
                centre_price=float(s * p[0, 0]),
                mode_price=float(s * p[1:, 0].sum()),
                second=(3 - 2 * p[0]).tolist(),
                marked_tip=float(measured[2, 0]),
                coherent_tip=float(p[2, 0]),
            )
        )
    q = 2 * c * c - 1
    d = np.diff([item["second"][1] for item in out])
    contrast = d[2] - 2 * q * d[1] + d[0]
    assert abs(contrast - (9 / 8 + (0.5 + 1 / sqrt(2)) * q + sqrt(2) * q * q)) < 1e-13
    assert contrast > 0.867 and abs(out[-1]["coherent_tip"] - 1 / 16) < 1e-13
    return out, float(contrast)


def original_input(chart, b, n, r, drift):
    # Common translated c5 launch of joint_field/balance. Project y onto cycles.
    inc = sp.Matrix(
        [[face.get(i, 0) for face in chart.curl[:-1]] for i in range(len(chart.seams))]
    )
    e = sp.zeros(len(chart.seams), 1)
    for pair, val in [((10, 36), -3), ((36, 39), -1), ((36, 74), -1)]:
        e[chart.index[pair]] = val
    projection = b.dot(inc * (inc.T * inc).inv() * (inc.T * e))
    # Exact bound using the band in influence/ELECTRIC.md and one measured variance.
    tmax = sp.Rational(15, 16)
    smin = sp.Rational(73, 100)
    umin = sp.Rational(34, 100)
    c = 1 - r / 2
    assert 0 < c and smin**2 < 1 - c * c and umin**2 < 1 - tmax * tmax
    divisor = 2 * smin * umin * (1 - c * tmax + smin * umin)
    centred = drift / (4 * divisor)
    displacement = r * projection**2 / (108 * smin * n)
    ceiling = centred + displacement
    assert ceiling < sp.Rational(72, 1000)
    # P(centre | zero quanta) < .201 after four visits.
    assert (sp.Rational(9, 16) - (2 * c * c - 1) / (2 * sp.sqrt(2))) / 3 < sp.Rational(
        201, 1000
    )
    return dict(
        projection=str(projection),
        centred_cap=float(centred),
        displacement_cap=float(displacement),
        number_cap=float(ceiling),
        first_cap=float(sp.Rational(1, 6) + ceiling / 2),
        fourth_cap=float((201 + 799 * ceiling) / 1000),
    )


def trial(chart, k, b, z):
    # b selects the unnormalised mode. z represents K b on the transverse space.
    n = b.dot(k * b)
    r = z.dot(k * b) / n
    w = z - r * b
    assert n > 0 and 0 < r < 1 and w.dot(k * b) == 0 and w.dot(k * w) > 0
    c = 1 - r / 2
    p = (b * w.T + w * b.T) / n
    assert (k * (k * b - p * k * b - r * b)).is_zero_matrix
    # Differences after a charge-return pulse with delta y=-3 K b and delta t=0.
    initial = -3 * k * b
    free = 2 * initial - k * initial
    changed = free + k * p * initial
    assert changed == 2 * c * initial
    # Pick a receiver away from the charge, blind to the first pulse.
    options = [
        i
        for i, e in enumerate(chart.seams)
        if not initial[i] and free[i] and not set(e).intersection({10, 11, 13})
    ]
    key = chart.index[(6, 20)]
    if key not in options:
        key = max(options, key=lambda j: abs(free[j]))
    visits, contrast = shots(float(c))
    return dict(
        original_input=original_input(chart, b, n, r, w.dot(k * w) / n),
        norm_squared=str(n),
        r=str(r),
        cosine=str(c),
        partner_norm_squared=str(w.dot(k * w) / n),
        cost=sqrt(float(1 - c * c)),
        variance=1 / (4 * CHI * sqrt(float(1 - c * c))),
        pair_weights=[
            [list(chart.seams[i]), str(b[i]), str(z[i])]
            for i in range(k.rows)
            if b[i] or z[i]
        ],
        receiver=list(chart.seams[key]),
        free_at_two=str(free[key]),
        active_at_two=str(changed[key]),
        contrast=contrast,
        visits=visits,
    )


def read(mounted=False):
    setup = check_chart(mounted)
    chart, _, k, _ = matrices()
    results = {
        name: trial(chart, k, b, z) for name, (b, z) in directions(chart, k).items()
    }
    raw = (Path(__file__).parent / "../influence/electric.json").read_bytes()
    prior = json.loads(raw)
    assert prior["manifest"] == setup["manifest_sha256"]
    y = prior["response_changes"]
    # A's first two measured electric samples alone select its gap.
    r = 2 - y[2][0][0] / y[1][0][0]
    assert abs(r - float(sp.Rational(results["one_combination"]["r"]))) < 1e-14
    return dict(
        manifest=setup["manifest_sha256"],
        field_sha256=sha256(raw).hexdigest(),
        r_from_two_means=float(r),
        **results,
    )


if __name__ == "__main__":
    cli(read, __file__)
