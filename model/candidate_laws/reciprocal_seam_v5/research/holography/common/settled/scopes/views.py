"""Survey a simultaneous rim with separate angular and clock records."""

import json
from functools import cache
from math import log2, sqrt

import numpy as np

from ..sky import sky
from ..skyboost import compare as b
from ..skyboost import filters
from .window import metric, tangent

SEED = 202612171255
SIGNS = 1 << 25
ARRIVALS = 1 << 25
R = 0.75
PAD = "1h001h00"


@cache
def clifford():
    # Orthogonal action of the native quarter turns. Ignore common phase.
    words = {}
    pending = [""]
    while pending:
        code = pending.pop(0)
        a = b.native(code, 2)[0]
        p = float(np.trace(a.conj().T @ a).real / 2)
        b.close(a.conj().T @ a, p * sky.EYE)
        action = np.array(
            [
                [np.trace(x @ a @ y @ a.conj().T).real / (2 * p) for y in sky.PAULI]
                for x in sky.PAULI
            ]
        )
        b.close(action, action.round())
        key = tuple(action.round().astype(int).ravel())
        if key in words:
            continue
        words[key] = (code, round(-log2(p)))
        pending.extend((code + "0", code + filters.ROTATE_Z))
    assert len(words) == 24
    return words


def operators(axis):
    # Equalize admission across identity, XYZ and the frame half-turn.
    about = 2 * np.outer(axis, axis) - np.eye(3)
    actions = [np.eye(3), *(2 * np.outer(e, e) - np.eye(3) for e in np.eye(3)), about]
    raw = [clifford()[tuple(a.round().astype(int).ravel())] for a in actions]
    power = max(j for _, j in raw)
    codes = [code + PAD * (power - j) for code, j in raw]
    for code in codes:
        a = b.native(code, 2)[0]
        b.close(a.conj().T @ a, 2.0**-power * sky.EYE)
    return codes, 2.0**-power


def banks(f, strong, r, *, clock_slope=None):
    g, *v = f.normal
    g = float(g)
    w = np.array(v, float)
    norm = np.linalg.norm(w)
    axis = w / norm if norm else np.eye(3)[2]
    codes, keep = operators(axis)
    mix = (1 - g * r) * np.array([0.25, 0.25, 0.25, 0.25, 0])
    mix[0] += r
    mix[[0, 4]] += r * (g - 1) / 2
    assert mix.min() >= 0 and abs(mix.sum() - 1) < 1e-14
    code = strong.code * (2 if np.count_nonzero(w) == 1 else 1)
    flip = next(j for j, x in enumerate(axis) if x == 0)
    clocks = [codes[i] + code for i in (0, 1 + flip)]
    h = [b.native(c, 2)[0] for c in clocks]
    a, d = [x.conj().T @ x for x in h]
    efficiency = float(np.trace(a).real / 2)
    b.close(a + d, 2 * efficiency * sky.EYE)
    beta = float(np.linalg.norm(a - d, ord=2) / (2 * efficiency))
    scale = r / sqrt(1 - r * r) if clock_slope is None else clock_slope
    damp = scale * norm / beta if norm else 0.0
    assert damp <= 1
    return codes, keep, mix, clocks, efficiency, damp


def matrix(a, rho):
    return a @ rho @ a.conj().T


def expose(setup, axis, sign):
    codes, keep, mix, clocks, eta, damp = setup
    prep, _, p = b.prepare(sky.AXES[axis])
    v = prep[:, int(sign < 0)] / sqrt(p)
    rho = np.outer(v, v.conj())
    transfers = [b.native(code, 2)[0] for code in codes]
    m = sum(t * matrix(z, rho) for t, z in zip(mix, transfers, strict=True))
    b.close(np.trace(m), keep)
    signs = np.array(
        [
            np.trace((x - y) @ m).real / keep
            for x, y in (sky.effects(True, i) for i in sky.AXES)
        ]
    )
    raw = np.array([np.trace(matrix(b.native(c, 2)[0], rho)).real for c in clocks])
    b.close(raw.sum(), 2 * eta)
    h = ((1 + damp) * raw + (1 - damp) * raw[::-1]) / 2
    return signs, b.Q * p * keep, b.Q * p * h


def arrival(h, rng, size=ARRIVALS):
    # Joint generating function of misses and local record highs. Truncate
    # on an event with union probability below 10^-11 over 120 banks.
    a = -np.log1p(-h)
    cutoff = 50 if size <= (1 << 29) else 65
    sizes = np.arange(1, 1 + int(np.ceil(cutoff / a)))
    tally = rng.poisson(size * np.exp(-a * sizes) / sizes)
    return [int(tally.sum()), int(sizes @ tally)]


def record(setup, axis, sign, rng):
    s, p, h = expose(setup, axis, sign)
    return {
        "positive": rng.binomial(SIGNS, np.clip((1 + s) / 2, 0, 1)).tolist(),
        "losses": rng.negative_binomial(SIGNS, p, 3).tolist(),
        "returns": [arrival(v, rng) for v in h],
    }


def fit(readings):
    angles = []
    clocks = []
    for row in readings:
        angles.append(2 * np.array(row["positive"]) / SIGNS - 1)
        a, bound = row["returns"]
        clocks.append(np.tanh((bound[0] - a[0]) / (2 * ARRIVALS)))
    a, t = np.array(angles), np.array(clocks)
    return (a[::2] - a[1::2]).T / 2, (t[::2] - t[1::2]) / 2


def compare(mat, t, n):
    e = tangent(n)
    x = mat @ n
    d = t / (1 - (t @ n) ** 2)

    def ratio(rate):
        m = metric(x, mat, rate)
        return sqrt(np.linalg.det(e.T @ m @ e)) / R**2

    return ratio(d), ratio(np.zeros(3))


def one(f, strong, rng):
    setup = banks(f, strong, R)
    g, *w = map(float, f.normal)
    w = np.array(w)
    target = R * (np.eye(3) + np.outer(w, w) / (1 + g))
    goal = R * w / sqrt(1 - R * R)
    readings = []
    for i in range(3):
        for sign in (1, -1):
            x, _, h = expose(setup, i, sign)
            b.close(x, sign * target[:, i])
            b.close((h[0] - h[1]) / sum(h), sign * goal[i])
            readings.append(record(setup, i, sign, rng))
    a, t = fit(readings)
    pole = w / np.linalg.norm(w) if g > 1 else np.eye(3)[2]
    v = tangent(pole)
    sites = [pole, *v.T, *[(pole + z) / sqrt(2) for z in v.T]]
    ratios = [compare(a, t, n) for n in sites]
    return {
        "normal": list(map(str, f.normal)),
        "codes": setup[0],
        "weights": setup[2].tolist(),
        "opposite_codes": setup[3],
        "retain_orientation": float((1 + setup[5]) / 2),
        "inputs": readings,
        "angular_error": float(abs(a - target).max()),
        "tanh_error": float(abs(t - goal).max()),
        "gram_defect": float(
            abs(a.T @ a - R**2 * np.eye(3) - (1 - R**2) * np.outer(t, t)).max()
        ),
        "area_ratios": ratios,
        "max_area_error": max(abs(m - 1) for m, _ in ratios),
        "static_equator": ratios[1][1],
    }


def run():
    reg = sky.registration()
    rng = np.random.default_rng(SEED)
    rows = [
        one(f, s, rng)
        for f, s in zip(filters.survey(True), filters.survey(False), strict=True)
    ]
    return {
        "registration": reg,
        "R": R,
        "seed": SEED,
        "signs": SIGNS,
        "arrivals": ARRIVALS,
        "maxima": {
            k: max(v[k] for v in rows)
            for k in (
                "angular_error",
                "tanh_error",
                "gram_defect",
                "max_area_error",
                "static_equator",
            )
        },
        "surveys": rows,
        "erased_launch": withheld(rng),
    }


def withheld(rng):
    """Same aperture, no access to the bright launch after the reference mixing."""
    good = list(filters.survey(True))[5]
    deep = list(filters.survey(False))[5]
    setup = banks(good, deep, R)
    pure, p, h = expose(setup, 2, 1)
    dark, pm, hm = expose(setup, 2, -1)
    b.close(p, pm)
    # An unknown previous coin selects Z+ or Z-. Erase the coin before the detector.
    f = (1 + R) / 2
    x = f * pure + (1 - f) * dark
    y = f * h + (1 - f) * hm
    trials = rng.negative_binomial(SIGNS, p) + SIGNS
    return {
        "post_mix_expected": float(x[2]),
        "bright_expected": float(pure[2]),
        "offered": int(trials),
        "positive": int(rng.binomial(SIGNS, (1 + x[2]) / 2)),
        "returns": [arrival(a, rng) for a in y],
        "post_mix_clock_expected": float(0.5 * np.log(y[0] / y[1])),
        "bright_clock_expected": float(0.5 * np.log(h[0] / h[1])),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
