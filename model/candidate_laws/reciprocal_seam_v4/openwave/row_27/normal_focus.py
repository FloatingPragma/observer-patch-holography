"""Do four first arrivals measure normal spreading on the calibrated plane?"""

from fractions import Fraction as Fr
from math import log, hypot, sin, pi, exp
import json
from pathlib import Path
import numpy as np
from . import visitor_flight as vf
from ..row_26 import bin_profile as bp

OUT = Path(__file__).with_suffix(".json")
GUIDE = OUT.with_name("guide_scale.json")
n = bp.n


def paths(target, t):
    """All paths ending on target, no earlier detector interrogation."""
    past = ["L"]
    for i in range(1, t + 1):
        step = {a: b for edge in vf.pairs(i) for a, b in (edge, edge[::-1])}
        past = [p + q for p in past for q in (p[-1] + step.get(p[-1], ""))]
    return [p for p in past if p[-1] == target]


def hit(target, t):
    branches = paths(target, t)
    if not branches:
        return np.zeros_like(n.ID)
    u = sum(map(vf.column, branches))
    return u.conj().T @ u


def launches():
    # F from the common exterior comparison. R has the same total exchange.
    d = vf.ep.differences()
    dr = bp.h.c.launch_directions()["R"]
    rho = n.ID / 20
    sources = {
        "blank": rho,
        "F+": rho + d["F"] / 2**20,
        "F-": rho - d["F"] / 2**20,
        "R+": rho + 816 * dr / 2**20,
        "control": rho + d["minus_V0"] / 4096,
    }
    for x in sources.values():
        assert np.linalg.eigvalsh(x).min() > 0 and abs(np.trace(x) - 1) < 1e-13
    return sources


def observed(delay):
    m1, m6 = hit("1", 3 + delay), hit("6", 6 + delay)
    out = {}
    for label, rho in launches().items():
        short, long = vf.both(m1, rho), vf.both(m6, rho)
        # Order in each pair is forward then reversed source and receiver.
        r = sum(map(log, short)) - sum(map(log, long))
        out[label] = dict(
            short=short,
            long=long,
            log_ratio=r,
            log_shift=r - out["blank"]["log_ratio"] if label != "blank" else 0.0,
        )
    return out


def geometry():
    guide = json.loads(GUIDE.read_text())
    src = guide["entries"]["1235"]
    assert guide["manifest"] == json.loads(bp.h.c.INPUTS.read_text())["manifest"]
    # Offsets relative to the midpoint of 34, in units h/2 and sqrt(3)h/2.
    xy = [(-4, -1), (-2, -1), (-1, 0), (1, 0), (2, -1), (4, -1)]
    for ij, d in src["squares"].items():
        (x, y), (u, v) = (xy[int(k) - 1] for k in ij)
        assert 4 * d == (x - u) ** 2 + 3 * (y - v) ** 2
    return guide["manifest"], src["owners"]


def prediction():
    b2 = Fr(3, 4)

    def f(d, c):
        return b2 * d / 150 * (1 - Fr(9, 35) * (b2 + c + Fr(d, 20)))

    near, far = f(1, Fr(9, 4)), f(9, Fr(1, 4))
    slope = 2 * (far - near)
    assert slope == Fr(19, 350)
    loss = Fr(9, 40) * Fr(1632, 2**20)
    alpha = Fr(21, 2) * loss
    # On these segments |1-9u²/7|<=1. The normalized Volterra operator
    # on j(x)/x has sup norm <= |alpha| b² L²/(6 R⁴).
    beta = alpha * b2 * 9 / 150
    q = beta / (1 - beta)
    remainder = 4 * (beta * q + q * q / (2 * (1 - q)))
    eps = 1 / 100000
    allowance = -8 * log(1 - eps)
    assert float(slope * alpha - remainder) > 2 * allowance
    return dict(
        R2=5,
        impact2=str(b2),
        near=str(near),
        far=str(far),
        slope=str(slope),
        relative_count_loss=float(loss),
        trial_amplitude=float(alpha),
        predicted_log_shift=float(slope * alpha),
        linear_error=float(remainder),
        relative_error_per_intensity=eps,
        error_on_log_shift=allowance,
    )


def report():
    manifest, owners = geometry()
    w = hypot(pi / 4, 1 / 216)
    p = (pi / 4 * sin(w) / w) ** 2
    first = []
    for target, t, prob in [("1", 3, p * p * (1 - p)), ("6", 6, p**5)]:
        assert all(not paths(target, i) for i in range(t))
        [route] = paths(target, t)
        assert np.max(abs(hit(target, t) - prob * n.ID)) < 1e-13
        first.append(route)
    front, late = observed(0), observed(3)
    assert all(abs(x["log_shift"]) < 1e-12 for x in front.values())
    return dict(
        manifest=manifest,
        entry=1235,
        owners=owners,
        front_paths=first,
        geometric_trial=prediction(),
        flat_ratio=81,
        front_ratio=exp(front["blank"]["log_ratio"]),
        front=front,
        later=late,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
