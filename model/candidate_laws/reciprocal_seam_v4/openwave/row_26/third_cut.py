"""Two origins of the four-holder support of 481, and a conditional clock test."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import phase_capacity as pc

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**11


def pack(a):
    return np.rint(UNIT * np.asarray(a)).astype(np.int64).tolist()


def ancestors(origin, n):
    active = {2}
    for k in reversed(range(n)):
        for i in range((k + origin) % 2, 4, 2):
            if active.intersection([i, i + 1]):
                active.update([i, i + 1])
    return sorted(active)


def margin(rho, i, j):
    """Initial register i through j inclusive. No measurement on the exterior."""
    n, d, m = 3**i, 3 ** (j + 1 - i), 3 ** (4 - j)
    return np.einsum("abcadc->bd", rho.reshape(n, d, m, n, d, m))


def coded(rho, side):
    """Entropy increment from the calibrated pulse on the indicated end."""
    n = len(rho) // 3
    if side:
        p = np.arange(n * 3).reshape(n, 3).T.ravel()
        rho = rho[np.ix_(p, p)]
    a = rho.reshape(3, n, 3, n).transpose(0, 2, 1, 3).reshape(9, -1)
    pooled = (
        (pc.channel() @ a)
        .reshape(3, 3, n, n)
        .transpose(0, 2, 1, 3)
        .reshape(3 * n, 3 * n)
    )
    return pc.entropy(pooled) - pc.entropy(rho)


def hits(x, origin, side):
    """Independent ±π/6 timing challenge at 481 from either end."""
    p = pc.port.rays()[0]
    out = []
    for sign in (1, -1):
        gate = pc.port.exposure(sign * pc.port.ANG)
        op = np.kron(np.eye(81), gate) if side else np.kron(gate, np.eye(81))
        r = op @ x @ op.conj().T
        arm = []
        for j in range(3):
            r = pc.b.step(r, (j + origin) % 2) / 4
            arm.append(float((p.conj() @ margin(r, 2, 2) @ p).real))
        out.append(arm)
    return out


def survey(x, origin):
    ranges = [(1, 3), (origin, 3 + origin), (0, 4)]
    gains = [coded(margin(x, *pair), origin) for pair in ranges]
    a, b, c = gains
    return dict(
        support=[ancestors(origin, n) for n in (1, 2, 3)],
        gains=pack(gains),
        fraction=pack((b - a) / (c - a)),
        from_ends=pack([hits(x, origin, side) for side in (0, 1)]),
    )


def geometry(A, B):
    """Synthetic check with zero intercept, flat A and the B outer radius unit."""
    x, y, _ = np.sqrt(B / B[-1])
    k = np.sqrt(A[-1] / B[-1])

    def flat(a, b):
        return (b**3 - a**3) / 3

    def vol(h, t):
        return quad(lambda r: r * r / np.sqrt(1 - h / r), x, t)[0]

    h = brentq(lambda h: vol(h, 1) - flat(x, k), 0, 0.19 * x)
    z3, z4 = (1 - h / np.array([x, y])) / (1 - h)
    frac = (y * y - x * x) / (1 - x * x)
    secant = (1 - frac) * z3 + frac
    return dict(
        x=x,
        y=y,
        k=k,
        h=h,
        clock3=z3,
        clock4=z4,
        linear=secant,
        middle_volume_gain=vol(h, y) - flat(x, y),
        lost_outer=flat(1, k),
    )


def read():
    source = pc.OUT.read_bytes()
    metadata, x = pc.samples()
    assert json.loads(source)["chart"] == metadata["chart"]
    a = pc.b.sr.inputs()[1][0]
    data = {
        name: [survey(x[name], 0), survey(a @ x[name] @ a.conj().T, 1)]
        for name in ("A", "B")
    }
    control = geometry(*(np.array(v[0]["gains"]) / UNIT for v in data.values()))
    return dict(
        **metadata,
        phase_capacity_sha256=sha256(source).hexdigest(),
        unit=UNIT,
        results=data,
        synthetic={k: pack(v) for k, v in control.items()},
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
