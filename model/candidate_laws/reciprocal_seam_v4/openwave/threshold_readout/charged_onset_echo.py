"""Which charge lines survive in a delayed two-pulse interference experiment?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...research.free_records.box import cli
from . import mixed_scale as m

STRENGTH = 9
N = 32
HELD = 47


def lines():
    a, b = np.arcsin([0.25, 0.75])
    t = np.pi
    return np.array([0, a, b, t / 2, t - b, t - a])


def decoder():
    # Only algebraically distinct differences. The minimum separation is >.12.
    q = lines()
    gaps = np.sort((q[:, None] - q).ravel())
    omega = gaps[np.r_[True, np.diff(gaps) > 1e-8]]
    design = np.exp(-1j * np.outer(np.arange(1, N + 1), omega))
    inverse = np.linalg.pinv(design)
    held = np.exp(-1j * HELD * omega) @ inverse
    return omega, inverse, held


def overlaps(bank):
    p, q = np.asarray(bank).T
    return (2 * p - 1) + 1j * (2 * q - 1)


def readouts(a, b):
    return [float(np.linalg.norm(a + z * b) ** 2 / 4) for z in (1, -1j)]


def transfer(chart, paths, field, counts):
    """Return the complete arm in physical site order, including all held loops."""
    s, order = m.sector(chart, field)
    assert [sorted(order[list(j)]) for j in s.layers] == [[2], [1, 3], [0, 4]]
    held = m.exterior_square(chart, paths, field) + 4 * (12 - 6)
    u = np.column_stack([s.evolve(counts, v) for v in np.eye(6)])
    ix = np.argsort([m.GUIDE.index(s.owners[w.index(5)]) for w in s.words])
    return u[np.ix_(ix, ix)] * np.exp(-1j * counts * held / 108)


def coincident(chart, paths, h):
    """Use the complete circulation norm, including all common return edges."""

    def outside(v):
        return m.exterior_square(chart, paths, v)

    cost = (outside(h) + outside(-h) - 2 * outside(0 * h)) // 2
    rays = [
        transfer(chart, paths, i * h, 1) @ np.ones(6) / np.sqrt(6) for i in range(3)
    ]
    ports = [readouts(rays[j], rays[j + 1]) for j in (0, 1)]
    a, b = overlaps(ports)
    return dict(
        external_norm2=cost,
        ports=ports,
        coefficient=float(-np.angle(b / a) / (2 * (cost + h @ h))),
    )


def experiment(chart, paths, h):
    zero = np.zeros(5, int)
    field = STRENGTH * h
    idle = transfer(chart, paths, zero, 1)
    pulse = transfer(chart, paths, field, 1)
    free = transfer(chart, paths, zero, 3)
    # The last two counts of the first sweep remain undriven. Complete
    # the prefix with the same registered matchings on both arms.
    s, _ = m.sector(chart, zero)
    ix = np.argsort([m.GUIDE.index(s.owners[w.index(5)]) for w in s.words])
    held = m.exterior_square(chart, paths, zero) + 4 * (12 - 6)
    tail = np.eye(6)

    for layer in s.layers[1:]:
        tail = expm(-1j * s._generator(layer)[np.ix_(ix, ix)]) @ tail
    tail *= np.exp(-2j * held / 108)
    np.testing.assert_allclose(tail @ idle, free, rtol=0, atol=1e-13)
    uniform = np.ones(6) / np.sqrt(6)
    before = [tail @ gate @ uniform for gate in (idle, pulse)]
    bank = []
    for n in range(1, HELD + 1):
        if n <= N or n == HELD:
            bank.append([readouts(idle @ v, pulse @ v) for v in before])
        before = [free @ v for v in before]
    off, on = map(overlaps, np.asarray(bank).transpose((1, 0, 2)))
    diff = on - off
    omega, inverse, held = decoder()
    coef = inverse @ diff[:-1]
    return dict(
        profile=h.tolist(),
        simultaneous=coincident(chart, paths, h),
        ports=bank,
        coefficient_moduli=abs(coef).tolist(),
        predicted_modulus=float(abs(held @ diff[:-1])),
        measured_modulus=float(abs(diff[-1])),
    )


def read(mounted=False):
    raw = Path(m.__file__).with_suffix(".json").read_bytes()
    reference = json.loads(raw)
    chart, _ = m.wiring(mounted)
    assert chart == reference["chart"]
    base = reference["guides"]["6"]
    wires = base["panels"]["broad"]["closures"]
    rows = {}
    for name in ("broad", "fine", "endpoint"):
        if name == "endpoint":
            h = np.array([1, 0, 0, 0, 0])
        else:
            p = base["panels"][name]
            assert p["closures"] == wires
            h = np.array(p["a"]) + p["b"]
        rows[name] = experiment(chart, wires, h)
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        calibration_sha256=sha256(raw).hexdigest(),
        holders=chart["holders"][:6],
        strength=STRENGTH,
        delays=[*range(1, N + 1), HELD],
        gap=base["calibration"]["gap"],
        frequencies=decoder()[0].tolist(),
        panels=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)
