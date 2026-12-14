"""Two direct native port messages and the conditional sweep between radii L and 2L."""

from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from . import paired_tags as tags
from ..row_26 import live_source as source, regional

UNIT = 10**11
OUT = Path(__file__).with_suffix(".json")
DELAY = 64


def pack(x):
    return np.rint(np.asarray(x) * UNIT).astype(np.int64).tolist()


def endings():
    # Orthogonal helicities of a native vertex and its opposite. Write the
    # contact in this shared basis, so the two exposures use axes 0 and 1.
    eye = np.eye(3)
    turn = np.eye(9) - (1 + 1j) * source.o.patch.a.ODD
    out = []
    for p in eye[:2]:
        axis = np.outer(p, p)
        test = np.kron(axis, eye)
        row = []
        for sign in tags.SIGNS:
            pulse = eye + np.expm1(1j * sign * tags.port_pulse.ANG) * axis
            u = turn @ np.kron(eye, pulse)
            row.append(u.conj().T @ test @ u)
        out.append(row)
    return np.asarray(out)


def flight(x, a, carry, effects):
    unmarked = a @ x @ a.conj().T
    first, joint, errors = [], [], []
    for sign in tags.SIGNS:
        after = tags.send(x, sign, a)
        first.append(tags.plus(after))
        row = []
        for result in tags.SIGNS:
            y = tags.mark(after, result)
            errors.append(np.linalg.norm(y / np.trace(y) - unmarked))
            z = carry @ y @ carry.conj().T
            pair = source.o.region(z, 0, 2)
            row.append(np.einsum("ksij,ji->ks", effects, pair).real)
        joint.append(row)
    return dict(first_plus=pack(first), joint_hit=pack(joint), branch_norm=pack(errors))


def gap(odd):
    return log((1 - odd) / (2 * odd))


def geometry(slopes, p, dp):
    # All angular and clock bounds below are multiplied by eta L^2.
    a, b, c = slopes / (8 * pi)
    floor = 2 * a
    ceiling = 2 * (3 * c - 2 * b) / 5
    mean = 2 * (2 * b - a) / 3
    s = 0.5
    w1, w2 = 1 / sqrt(1 - s * s), 1 / sqrt(4 - s * s)
    penalty = w1 - w2 / 2 - 2 * (1 / (2 * w2) - 1 / w1) / s**2
    angular = s * ((w1 - w2) * floor - penalty * mean)
    clock = floor - ceiling / 2
    drift = -dp / (p * (1 - p) * gap(p))
    return dict(
        eta_L2_times_sweep_floor=pack(angular),
        eta_L2_times_log_clock_floor=pack(clock),
        fixed_wait_log_slope_per_share=pack(drift),
        eta_L2_times_fixed_share_ceiling=pack(clock / drift),
    )


def control(d):
    # Synthetic, normalized to inner volume moment 18. Only radii 0..2.
    def h(x):
        a = 5670 / 89
        if x <= 1:
            return a * (1 - (1 - x * x) ** 3)
        y = x - 1
        return a + (162 - 7 * a / 3) * (84 / 125) * y**3 * (10 - 15 * y + 6 * y**2)

    def n(x):
        return d * 64 * (x - 1) ** 3 * (2 - x) ** 3 * (2 * x - 3)

    def sweep(x):
        p = sqrt(1 - 0.25 / x**2)
        return 0.5 / x**2 * (h(x) / p + n(x) / p**3)

    return [
        quad(lambda x: x**2 * h(x), 0, 1)[0],
        quad(lambda x: x**2 * h(x), 1, 2)[0],
        quad(lambda x: h(x) - n(x), 1, 2)[0],
        quad(sweep, 1, 2)[0],
    ]


def read():
    raw = regional.OUT.read_bytes()
    data = json.loads(raw)
    assert source.shared_relays.preparation(4) == data["chart"]
    states, (a, b) = source.inputs()
    effects = endings()
    carry = np.linalg.matrix_power(b @ a, DELAY // 2 - 1) @ b
    tables, odds = {}, {}
    for key in ("reference", "one_percent", "uniform"):
        rho = states[key]
        even = a @ rho @ a.conj().T
        assert np.linalg.norm(b @ even @ b.conj().T - rho) < 1e-12
        repeats = [
            np.vdot(source.repeat_effect(side), source.o.region(inp, start, 2)).real
            for inp, start, side in ((rho, 0, False), (rho, 0, True), (even, 1, False))
        ]
        assert np.ptp(repeats) < 1e-12
        odds[key] = 3 - 4 * repeats[0]
        tables[key] = {"repeat": pack(repeats)}
        if key != "uniform":
            tables[key].update(flight(rho, a, carry, effects))
    p, dp = odds["reference"], odds["uniform"] - odds["reference"]
    slopes = np.array(data["cases"]["uniform"]["slope"]) / data["scale"]
    assert np.max(abs(slopes - gap(p) * dp * regional.COUNT / 190)) < 1e-10
    return dict(
        chart=data["chart"],
        regional_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        sender=290,
        receiver=291,
        separation=DELAY,
        arrivals=[1, DELAY + 1],
        signs=list(tags.SIGNS),
        weak_eps=str(tags.w.EPS),
        records=tables,
        prediction=geometry(slopes, p, dp),
        synthetic={str(d): pack(control(d)) for d in (0, 2000)},
        proper_tick_ratio=None,
        measured_sweep=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
