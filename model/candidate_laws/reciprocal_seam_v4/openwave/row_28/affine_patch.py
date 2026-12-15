"""Does a positive additive reading select a conformal metric on an affine cut family?"""

import json
from itertools import combinations
from pathlib import Path

import numpy as np

from ..row_26 import frame_entropy as fe, response_ranges as r
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
CLOCK_ERROR = 1e-4
ETA = np.diag([-1.0, 1, 1, 1])


def price_coordinates(p):
    p = np.asarray(p)
    if p.shape != (2, 2) or not np.allclose(p, p.conj().T):
        raise ValueError("Hermitian meter expected")
    return r.coordinates(p) / 2


def square(x):
    return float(x @ ETA @ x)


def patch(p):
    """Measured covector, in response units. Spacetime interpretation is conditional."""
    h = price_coordinates(p)
    a, b = np.linalg.eigvalsh(p)
    if a <= 0:
        raise ValueError("meter fails strict positivity")
    curvature = -square(h)
    require(abs(a * b - curvature) < 1e-11, "normalization")
    return h, curvature


def bounds(a, b, err):
    # Three sharp excess errors. 2.5,1.5,sqrt(6) on the two diagonals and off-diagonal.
    u = err * np.sqrt(20.5)
    if u >= a or 2 * u >= b - a:
        raise ValueError("unresolved sign or ordering")

    def norm(x, y):
        return 4 * x * y / (x + y) ** 2

    return [(a - u) * (b - u), (a + u) * (b + u)], [
        norm(a - u, b + u),
        norm(a + u, b - u),
    ]


def field_pair(x, y, gain1, gain2):
    """Only strict same-sign delay differences. Avoid all distributional poles."""
    t = x[0] - y[0]
    d = np.linalg.norm(x[1:] - y[1:])
    if abs(t) <= d + 1e-9:
        raise ValueError("ray with zero delay difference")
    # Rotate the polar axis along the measured difference.
    u, w = np.polynomial.legendre.leggauss(32)
    return -gain1 * gain2 * np.dot(w, (t - u * d) ** -2) / 2


def clean(x):
    return float(round(float(x), 10))


def panel(key, f):
    variation = r.md.response(key, f)
    pilot = variation["P"].diagonal().real
    p = fe.price(pilot)
    h, d = patch(p)
    a, b = np.linalg.eigvalsh(p)
    instant = r.Q.T @ variation["D"] @ r.Q
    require(abs(instant - np.diag([np.pi / 4, 0])) < 1e-11, "first sweep")
    # The charge report used to infer K involves no duration or odd-sign readout.
    _, observations = r.read(key, f)
    cuts = {label: r.coordinates(k) for label, k in observations.items()}
    acts = {label: h @ x for label, x in cuts.items()}
    held = {
        label: np.trace(variation["delayed"] @ rho).real
        for label, rho in r.ARMS.items()
    }
    diff = max(abs(acts[i] - held[i]) for i in acts)
    require(diff < 1e-7, "duration prediction")
    require(min(acts.values()) > 0, "measured frame")
    # Unit normalized common-detector prediction for a proposed surface coupling.
    timelike = {}
    for i, j in combinations(cuts, 2):
        x, y = cuts[i], cuts[j]
        s = square(x - y)
        if s >= -1e-8:
            continue
        direct = field_pair(x, y, held[i], held[j])
        predicted = acts[i] * acts[j] / s
        require(abs(direct - predicted) < 1e-7, "angular representation")
        timelike[i + "_" + j] = dict(predicted=clean(predicted), angular=clean(direct))
    require(len(timelike) >= 3, "timelike pilot panel")
    # Same response, three slots, no stress or wave coefficients fitted.
    c, k = bounds(a, b, CLOCK_ERROR)
    return dict(
        sharp_excess=np.round(pilot, 10).tolist(),
        covector=np.round(h, 10).tolist(),
        readings={i: [clean(acts[i]), clean(held[i])] for i in acts},
        first_sweep_rank=1,
        conserved_rank=2,
        conditional_curvature=clean(d),
        raw_error_interval=np.round(c, 10).tolist(),
        equal_gain_curvature=clean(d / h[0] ** 2),
        equal_gain_error_interval=np.round(k, 10).tolist(),
        conformal_term=clean(2 * d),
        angular_forecast=timelike,
    )


def report():
    key, homes = r.v.find(r.md.GROUP)
    panels = {str(f): panel(key, f) for f in r.v.FIELDS}
    for name in ["raw_error_interval", "equal_gain_error_interval"]:
        require(panels["0"][name][1] < panels["-1"][name][0], "different scales")
    return dict(
        group=r.md.GROUP,
        manifest_sha256=r.v.o.ci.g.PIN,
        homes=homes.tolist(),
        price_tolerance=CLOCK_ERROR,
        price_unit="radians per matched continuing record",
        fields=panels,
        observed_scalar_field_gain=None,
        calibrated_physical_curvature=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
