"""Estimate the fixed-volume response from terminal position frequencies alone."""

import json
from itertools import product
from pathlib import Path

import numpy as np

from . import spot_metric as s


OUT = Path(__file__).with_suffix(".json")
STEP = 0.018
DIAL = 1 / 12
REF = np.eye(3, dtype=int)
SETTINGS = np.vstack(
    (
        np.zeros((1, 3), dtype=int),
        REF,
        -REF,
        2 * REF,
        -2 * REF[0],
        REF[0] + REF[1],
        REF[0] + REF[2],
        REF[1] + REF[2],
    )
)
HELD = np.array([v for v in product([-1, 1], repeat=3) if np.prod(v) == 1])


def basis(x):
    a, b, c = x
    rr = x @ x
    return [
        1,
        a,
        b,
        c,
        a * a,
        b * b,
        c * c,
        a * b,
        a * c,
        b * c,
        a * rr,
        b * rr,
        c * rr,
        rr * rr,
    ]


def trials(forms, points):
    v = np.array([s.feature(s.CENTRE + STEP * x) for x in points])
    gains = np.linalg.norm(v @ s.settings(), axis=1) ** 2

    def prob(sign):
        return (
            np.einsum("xi,aij,xj->xa", v, forms[0] + sign * DIAL * forms[1], v)
            / gains[:, None]
        )

    return gains, np.stack([prob(-1), prob(1)])


def to_forms(coeff):
    """Represent the measured polynomial in (1,x,y,z,x²+y²+z²)."""
    m = np.zeros((coeff.shape[1], 5, 5))
    m[:, 0, 0] = coeff[0]
    m[:, 0, 1:4] = coeff[1:4].T / 2
    for i in range(3):
        m[:, 1 + i, 1 + i] = coeff[4 + i]
    for i, (j, k) in enumerate(((1, 2), (1, 3), (2, 3))):
        m[:, j, k] = coeff[7 + i] / 2
    m[:, 1:4, 4] = coeff[10:13].T / 2
    m[:, 4, 4] = coeff[13]
    return m + np.triu(m, 1).transpose(0, 2, 1)


def invert(gains, rates):
    design = np.array([basis(v) for v in SETTINGS])
    return np.array([np.linalg.solve(design, gains[:, None] * a) for a in rates])


def read(gains, rates):
    return np.array([to_forms(q) for q in invert(gains, rates)])


def group(x):
    """Keep all outcomes. The first label announces A or F."""
    y = x.copy()
    y[0] += y[5]
    return np.delete(y, 5, axis=0)


def summary(lo, hi):
    forms = (lo + hi) / 2
    slope = (hi - lo) / (2 * DIAL)
    eps = 1.0e-16
    p, g, r = s.metric(forms + 1j * eps * slope, np.zeros(3))
    return dict(
        min_prob=float(min(p.real)),
        metric_eigenvalues=(np.linalg.eigvalsh(g.real) / STEP**2).tolist(),
        scalar=float(r.real),
        derivative=float(r.imag / eps),
        volume_slope=float(np.trace(np.linalg.inv(g.real) @ g.imag) / eps / 2),
    )


def report():
    bank = []
    gains, _ = trials(s.panels(4, 0, [16])[16], SETTINGS)
    for tag in (4, 5):
        m = s.panels(tag, 0, [16])[16]
        _, hits = trials(m, SETTINGS)
        heldnorm, held = trials(m, HELD)
        prediction = np.array(list(map(basis, HELD))) @ invert(gains, hits)
        pred = prediction / heldnorm[:, None]
        lo, hi = read(gains, hits)
        bank.append(
            dict(
                probe=tag,
                frequencies=hits.tolist(),
                held=held.tolist(),
                max_held_error=float(abs(held - pred).max()),
                full=summary(lo, hi),
                merged=summary(group(lo), group(hi)),
            )
        )
    return dict(
        scope="Ideal terminal frequencies on prepared v4 releases. Fisher geometry only.",
        manifest_sha256=s.reg.DIGEST,
        terminal_cut=16,
        launch_cut=1,
        flux_GH=0,
        site_order=s.NAMES,
        source_rates=[0.25, 5 / 12],
        step=STEP,
        settings=SETTINGS.tolist(),
        held_settings=HELD.tolist(),
        normalizers=gains.tolist(),
        results=bank,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
