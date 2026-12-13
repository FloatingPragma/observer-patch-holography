"""Stationary frequency and opposite electric impulses on the same Level 202 triple."""

from hashlib import sha256
import json
from math import asin, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...research.free_records.box import cli
from ...runner import check
from ..rest_reference import beat
from .pair import TRIALS, mean, sample

SEED = 139521334
WAITS = (1, 2, 3, 4)
KICKS = (pi/4, -pi/4, pi/2, -pi/2)
ERR = sqrt(2 * log(1024 / 0.01) / TRIALS) + 1e-10
GAIN_ERR = (1 + sqrt(2)) * ERR


def booking(t):
    """Replay the two recorded contacts with the specified incoming reference."""
    lower = t["charge_A"] == -3
    h = t["write_AH"] - 3 * (not lower)
    first, f = t["birth_first"], t["gate_reference"]
    order = 1 if first else -1
    s = Sector(
        ((0, 1), (0, 2))[::order],
        {0: 5 if lower else 4, 1: 4 if lower else 5, 2: 0},
        (t["write_AH"], f)[::order],
    )
    ah, ab = np.array(s.fluxes).T[::order]
    x = (ab - ah + h - f) // 3
    assert np.array_equal(3*x, ab - ah + h - f)
    return s, x, h, f, first


def setup(t, g, chi):
    """Use one launch chart for the resting clock and the impulse trials."""
    s, x, h, f, first = booking(t)
    u, v = beat.block_meters(h, f, first, g, chi, np.exp(-2j*g))
    beat.verify_reduction(s, u, v)
    modes = []
    for sign, block in ((1, u), (-1, v)):
        _, vec = beat.multipliers(block)
        coefficients = []
        for j, word in enumerate(s.words):
            w = [word[r] for r in beat.PATH]
            assert x[j] == w.index(5) - 1
            q = 1 if w.index(4) < w.index(0) else sign
            coefficients.append(q * vec[w.index(5), 0] / sqrt(2))
        modes.append(np.array(coefficients))
    # Fix the relative preparation phase by positive real overlap at B.
    tag = np.array([0 if w[2] == 5 else 1 if w[2] == 0 else -1 for w in s.words])
    z = np.vdot(modes[0], tag*modes[1])
    if abs(z) < 0.1:
        raise ValueError("Insufficient order visibility")
    modes[1] *= z.conjugate() / abs(z)
    return s, x, tag, modes


def sweep(s, *, exchange=1.0, price=0.0):
    if exchange == 1 and price == 0:
        return np.stack([s.evolve(2, v) for v in np.eye(6)], axis=1)
    diag = np.diag(s.electric + price*np.array([w.count(5) for w in s.words]))
    eye = np.eye(6)
    u = eye
    for swap in s.swaps:
        u = expm(-1j*(diag + exchange*pi/4*(eye - eye[swap]))) @ u
    return u


def groups(values, v):
    """Each copy gives one of three mutually exclusive reports."""
    return [float(np.sum(abs(v[values == label])**2)) for label in (-1, 0, 1)]


def clock(tag, modes, u):
    return [
        [groups(tag, matrix @ (modes[0] + z*modes[1]) / sqrt(2)) for z in (1, 1j)]
        for matrix in (np.eye(6), u)
    ]


def kicks(x, mode, u):
    return [
        [groups(x, np.linalg.matrix_power(u, n) @ (np.exp(1j*q*x)*mode))
         for q in KICKS]
        for n in WAITS
    ]


def read_clock(rows):
    points = []
    err = 0.0
    for bank in rows:
        a, b = [mean(row, (-1, 0, 1)) for row in bank]
        z = complex(a, -b)
        if abs(z) <= sqrt(2)*ERR:
            raise ValueError("No visible line")
        err += asin(sqrt(2)*ERR / abs(z))
        points.append(z)
    start, stop = points
    gap = float(-np.angle(stop / start))
    if not err < gap < pi - err:
        raise ValueError("Unresolved positive frequency")
    return [gap - err, gap + err]


def gain(rows):
    a, b, c, d = [mean(row, (-1, 0, 1)) for row in rows]
    return a - b + (1-sqrt(2))*(c-d)/2


def decode(clock_rows, recoil_rows):
    line = read_clock(clock_rows)
    gains = []
    masses = []
    for history in recoil_rows:
        values = [gain(row) for row in history]
        if len(values) != len(WAITS) or values[0] <= GAIN_ERR:
            raise ValueError("Unresolved initial response")
        gains.append(values)
        masses.append([1 / (values[0] + GAIN_ERR), 1 / (values[0] - GAIN_ERR)])
    even, odd = masses
    diff = odd[0] - even[1], odd[1] - even[0]
    if diff[0] <= 0:
        raise ValueError("No positive inertia difference")
    return dict(
        line=line, gain=gains, inverse_first_response=masses,
        required_square_speed=[line[0]/diff[1], line[1]/diff[0]],
    )


def forecast(gains, spectrum):
    """Use two responses and the independent sector frequencies to predict two more."""
    a, b = gains
    x, y = [float(np.cos(t - spectrum[0])) for t in spectrum[1:]]
    u = 2 * (x + y)
    v = 1 + 4*x*y
    third = u*b - v*a
    fourth = u*third - (1+v)*b + u*a
    # The interval spectra enclose each root to 1e-10. Each input gain has
    # error GAIN_ERR, and the coefficient error contributes less than 1e-8.
    e3 = (abs(u) + abs(v))*GAIN_ERR + 1e-8
    e4 = abs(u)*e3 + (abs(1+v) + abs(u))*GAIN_ERR + 1e-8
    return [[third - e3, third + e3], [fourth - e4, fourth + e4]]


def measure(t, g, chi, rng, spectrum):
    s, x, tag, modes = setup(t, g, chi)
    u = sweep(s)
    first, second = modes
    for mode in modes:
        assert abs(abs(np.vdot(mode, u @ mode)) - 1) < 1e-13
    raw = [[sample(rng, r) for r in bank] for bank in clock(tag, modes, u)]
    trials = [
        [[sample(rng, r) for r in bank] for bank in kicks(x, v, u)] for v in modes
    ]
    predictions = [
        forecast([gain(r) for r in series[:2]], spectrum[key])
        for series, key in zip(trials, ("even_phase", "odd_phase"), strict=True)
    ]
    half = sweep(s, exchange=0.5)
    return dict(
        clock=raw, recoil=trials, reading=decode(raw, trials),
        stationary=[groups(x, v) for v in modes], forecast=predictions,
        half_exchange_overlap=[float(abs(np.vdot(v, half @ v))**2) for v in (first, second)],
    )


def read(mounted=False):
    if mounted:
        raise ValueError("This replay uses the deposited Level 202 records")
    inputs = {
        "release": beat.BASE / "long_13952.json",
        "calibration": beat.BASE / "intrinsic.json",
        "eligibility": Path(beat.__file__).with_name("eligible.json"),
        "lines": Path(beat.__file__).with_suffix(".json"),
    }
    data, ref, eligible, lines = [json.loads(p.read_bytes()) for p in inputs.values()]
    check(beat.read(), lines)
    assert eligible["manifest_sha256"] == data["manifest_sha256"] == ref["manifest_sha256"]
    groups_by_issuer = eligible["issuer_index"]["groups"]
    assert sum(x["count"] for x in groups_by_issuer) == eligible["counts"]["settled_B_0"]
    assert sorted(k for x in groups_by_issuer for k in x["panels"]) == sorted(data["panels"])
    rng = np.random.default_rng(SEED)
    panels = {}
    for key, t in sorted(data["panels"].items()):
        sample_triple = next(x for x in data["examples"] if key in x["panels"])
        panels[key] = dict(
            owners=sample_triple["owners"], footprint=sample_triple["footprint"],
            **measure(t, ref["exchange"], ref["electric"], rng, lines["panels"][key]),
        )
    return dict(
        release=lines["release"], run=data["run"], manifest_sha256=data["manifest_sha256"],
        inputs={k: sha256(v.read_bytes()).hexdigest() for k, v in inputs.items()},
        issuers=eligible["counts"]["settled_B_0"], panels=panels,
        trials=TRIALS, seed=SEED, gain_error=GAIN_ERR, waits=list(WAITS),
        electron_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
