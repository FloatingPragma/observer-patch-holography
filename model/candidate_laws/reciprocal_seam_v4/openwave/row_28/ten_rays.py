"""Reconstruct an interval form and log gain from finite two-copy measurements."""

import json
from pathlib import Path
from itertools import combinations

import numpy as np
from scipy.optimize import brentq

from . import affine_patch as ap
from ..row_26 import neutral_collision as signs
from ..rest_reference.eligible import require

r = ap.r
OUT = Path(__file__).with_suffix(".json")
PAIRS = list(combinations(range(4), 2))
STEP = 0.2
ANCHOR = np.array([0.5, 0, 0, 0])


def probes():
    directions = [np.zeros(3)]
    for a in np.eye(3):
        directions.extend([a / 2, -a / 2])
    for a, b in combinations(np.eye(3), 2):
        directions.append((a + b) / 2)
    return np.column_stack((np.ones(10), directions))


def prepare(x):
    """Mixtures in the three-slot family. Require interior frequencies."""
    k = np.einsum("k,kij->ij", x, r.PAULI) / 2
    rho = r.Q @ k @ r.Q.T + (1 - x[0]) * r.pure(r.S)
    if min(np.linalg.eigvalsh(rho)) <= 0:
        raise ValueError("support")
    return rho


def word(a, b):
    return signs.imaginary_product(signs.collision(a, b))


def separation(a, b):
    # Only three single-copy comparisons and three two-copy comparisons.
    p, q, z, _ = signs.modes(signs.single(a)) - signs.modes(signs.single(b))
    imag_sq = (word(a, a) + word(b, b) - 2 * word(a, b)) / 2
    return -4 * (p * q - z * z - imag_sq)


def finite_meter(g, a, b):
    def gain(x):
        return np.trace(g @ x).real

    return gain(a) * gain(b) / separation(a, b)


def invert(rows, step=STEP):
    """The reader uses only the paired readings and the ten preparation displacements."""
    u = probes()
    a, b = np.asarray(rows).T
    if len(a) != len(u) or max(np.max(a), np.max(b)) >= 0 or step <= 0:
        raise ValueError("strict timelike measurements")
    q = 2 / (step**2 * (a + b))
    slopes = (a - b) / (step * (a + b))
    design = np.column_stack([u**2, *[2 * u[:, i] * u[:, j] for i, j in PAIRS]])
    components = np.linalg.solve(design, q)
    metric = np.diag(components[:4])
    for value, (i, j) in zip(components[4:], PAIRS, strict=True):
        metric[i, j] = metric[j, i] = value
    # Only the first four independent directions calibrate the gain slope.
    fit = [0, 1, 3, 5]
    grad = np.linalg.solve(u[fit], slopes[fit])
    curvature = -grad @ np.linalg.solve(metric, grad)
    return metric, grad, curvature, float(np.max(abs(u @ grad - slopes)))


def area(k):
    """Area at unit Euclidean comparison radius, held three-volume 4π/3."""
    if k == 0:
        return 4 * np.pi
    if not 0 < k < 1:
        raise ValueError("local positive-curvature comparison")

    def residual(x):
        return 2 * np.pi * (x - np.sin(x) * np.cos(x)) / k**1.5 - 4 * np.pi / 3

    x = brentq(residual, 0, np.pi / 2, xtol=1e-14)
    return 4 * np.pi * np.sin(x) ** 2 / k


def panel(key, f):
    clocks = r.md.response(key, f)
    held = clocks["delayed"]
    ref = prepare(ANCHOR)
    rows = []
    control = []
    gain = ap.fe.price(clocks["P"].diagonal().real)
    h, k = ap.patch(gain)
    for u in probes():
        pair = []
        wrong = []
        for s in (1, -1):
            y = ANCHOR + s * STEP * u
            x = prepare(y)
            ep = finite_meter(held, ref, x)
            require(
                abs(ap.field_pair(ANCHOR, y, h @ ANCHOR, h @ y) - ep) < 1e-6,
                "current prediction",
            )
            pair.append(ep)
            # A nonlinear gain leaves the reference unchanged and the same delay support.
            wrong.append(ep * (1 + s * s * STEP**2 * (u[1:] @ u[1:])))
        rows.append(pair)
        control.append(wrong)
    g, grad, kh, error = invert(rows)
    require(abs(kh - k) < 1e-7 and error < 1e-9, "coefficient")
    require(np.max(abs(g - ap.ETA / (h @ ANCHOR) ** 2)) < 1e-5, "metric")
    require(abs(g - np.diag(g.diagonal())) < 1e-7, "off diagonal")
    bad = invert(control)
    require(
        abs(-bad[0][1, 1] / bad[0][0, 0] - 104 / 101) < 1e-9, "non-affine gain control"
    )
    c0, c1 = ap.bounds(*np.linalg.eigvalsh(gain), ap.CLOCK_ERROR)[0]
    return dict(
        readings=np.round(rows, 11).tolist(),
        metric_diagonal=np.round(g.diagonal(), 6).tolist(),
        max_off_diagonal_below=1e-7,
        log_slope=np.round(grad, 7).tolist(),
        held_error_below=1e-9,
        curvature=ap.clean(kh),
        conditional_area=ap.clean(area(k)),
        area_interval=np.round([area(c1), area(c0)], 8).tolist(),
        nonlinear_gain_mismatch=round(float(abs(1 + bad[0][1, 1] / bad[0][0, 0])), 7),
    )


def report():
    key, homes = r.v.find(r.md.GROUP)
    panels = {str(f): panel(key, f) for f in r.v.FIELDS}
    require(
        panels["0"]["area_interval"][0] > panels["-1"]["area_interval"][1],
        "separated forecasts",
    )
    return dict(
        group=r.md.GROUP,
        manifest_sha256=r.v.o.ci.g.PIN,
        homes=homes.tolist(),
        reference=ANCHOR.tolist(),
        step=STEP,
        directions=probes().tolist(),
        fields=panels,
        proper_area_record=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
