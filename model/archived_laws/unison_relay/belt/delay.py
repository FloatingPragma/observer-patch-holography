"""Two timed legs around the wait. Calibrate both bands from the same preparation."""

from math import sqrt, log1p
import json
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from ...unison_loom import balance
from ...unison_reply import packet
from . import runs, read


def fit(c, difference):
    # Opposite signed sends with common errors and the same stored source.
    # Unknown parameters are first angle amplitude and kick times drift.
    v = 3 * np.arcsin(difference[1:3, :, 1] / 6)
    y, z = v
    lap = c.T @ c
    basis = (np.sin(y / 3) + np.sin(y / 2)) @ lap
    strength = float(((2 * y - z) @ basis) / (basis @ basis))
    np.testing.assert_allclose(z, 2 * y - strength * basis, atol=1e-10, rtol=0)
    step = float(y @ c[0] / (c[0] @ c[0]))
    np.testing.assert_allclose(y, step * c[0], atol=1e-10, rtol=0)
    next_v = 2 * z - y - strength * (np.sin(z / 3) + np.sin(z / 2)) @ lap
    error = np.max(abs(difference[3, :, 1] - 6 * np.sin(next_v / 3)))
    other = np.max(abs(difference[1:3, :, 3] + 4 * np.sin(v / 2)))
    lam = np.linalg.eigvalsh(lap)
    response = strength * (1 / 3 + 1 / 2)
    omega = 2 * np.arcsin(np.sqrt(response * lam[[1, 4]] / 4))
    speed = sqrt((omega[1] ** 2 - omega[0] ** 2) / 4)
    return dict(
        step=step,
        strength=strength,
        withheld_error=float(max(error, other)),
        speed=speed,
    )


def signals():
    arms = {}
    for case, (key, (i, t, h)) in zip(runs.cases(), runs.load(), strict=True):
        name, n, q, s, g, mode, flip, j, k = case
        if name != key:
            raise ValueError("arm")
        if n != 0 or g != 33 or flip:
            continue
        _, edge = read.validate(i, t, h, g, s, q, mode, flip)
        arms[q, s, mode] = (t, edge)
    d = balance.design(i)[0]
    c = balance.loops(i, d)
    outputs = []
    for q in runs.POL:
        (p, a), (m, b) = [arms[q, s, "both"] for s in (1, -1)]
        if a == b:
            raise ValueError("unchanged choice")
        diff = (p["close"][:32] - m["close"][:32])[:, [9, 10]] * d[11, [9, 10]]
        contrast = diff[:, 0] - diff[:, 1]
        first = int(np.flatnonzero(abs(contrast) > 1e-8)[0]) + 1
        arrivals = []
        for s, actual in ((1, a), (-1, b)):
            a_t = arms[q, s, "A"][0]
            b_t = arms[q, s, "B"][0]
            z = a_t["close"][:36, 0] - b_t["close"][:36, 0]
            arrivals.append(int(np.flatnonzero(abs(z) > 1e-8)[0]) + 1)
            real = arms[q, s, "both"][0]
            np.testing.assert_allclose(
                read.sender(real),
                read.sender(a_t if actual == 9 else b_t),
                atol=1e-9,
                rtol=0,
            )
        if (first, arrivals) != (4, [36, 36]):
            raise ValueError("timing")
        outputs.append(
            dict(
                q=q,
                detected=first,
                contrast=float(contrast[first - 1]),
                reply=arrivals,
                **fit(c, p["rate"][:4] - m["rate"][:4]),
            )
        )
    return outputs


def model(compact, kind):
    # Return centre period relative to wall and light time in units R/c.
    if kind == "shell":
        b = 0.5
        z = sqrt((1 - compact) / (1 - compact / b))
        scale = b * z + sqrt(1 - compact) * (
            1 - b + compact * log1p((1 - b) / (b - compact))
        )
        return z, scale
    if kind == "fluid":
        y = sqrt(1 - compact)

        def inv(x):
            f = sqrt(1 - compact * x * x)
            return 2 * y / ((3 * y - f) * f)

        return 2 * y / (3 * y - 1), quad(inv, 0, 1, epsabs=1e-12)[0]
    if kind != "ordered":
        raise ValueError(kind)
    return (1 - compact) ** (-0.25), quad(
        lambda x: ((1 - compact) * (1 - compact * x * x)) ** (-0.25), 0, 1
    )[0]


def limit(speed, a, b, gate=33):
    wall = gate + 2 + a
    dwell = gate - 4 - b

    def solve(kind):
        def score(C):
            z, delay = model(C, kind)
            return 2 * delay / speed + dwell * z - wall

        return brentq(score, 0, 0.499999)

    return dict(
        speed=speed,
        head_start=a,
        early_exit=b,
        ratio=(wall - 2 / speed) / dwell,
        **{k: solve(k) for k in ("ordered", "fluid", "shell")},
    )


def examples(speed):
    # Illustrative arrival-bin fits with zero advance, same offset for the
    # blank q=0 and the signed arms. Solve inequalities, never fit energy.
    rows = []
    for kind in ("fluid", "shell"):
        for C in (0.0, 0.001, 0.01):
            z, scale = model(C, kind)
            d = scale / speed
            lo = 1 + d - 4 * z
            hi = 1 + d - 3 * z
            windows = []
            for g in (5, 6, 33, 257):
                lo = max(lo, g + 2 - g * z - d)
                hi = min(hi, g + 3 - g * z - d)
                windows.append([lo, hi])
            rows.append(dict(kind=kind, C=C, z=z, d=d, windows=windows))
    return rows


def report():
    data = signals()
    u = max(r["speed"] for r in data)
    return dict(
        receipt=packet.digest(runs.BOOK),
        traces=data,
        examples=examples(u),
        ratios=[
            limit(w, a, b)
            for w in (u, 0.4)
            for a, b in ((0, 0), (1, 0), (0, 1), (1, 1))
        ],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
