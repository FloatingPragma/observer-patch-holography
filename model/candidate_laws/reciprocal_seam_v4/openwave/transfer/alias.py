"""Compare two exact folded phase alternatives and one simultaneous sign reading."""

from cmath import exp
from itertools import combinations
from math import asin, atan, cos, pi, prod, sin, sqrt, tan

import numpy as np
from scipy.optimize import brentq

from . import branch

K = branch.K0
START, WIDTH = 220, 22
WORDS = list(combinations(range(WIDTH), 3))
INDEX = {w: j for j, w in enumerate(WORDS)}
HOME = (2, 10, 18)


def energy(n, p):
    g = atan(1 / n)
    return 2 * (g - asin(sin(g) * cos(p)))


def odd(n, p):
    return n / (n * n + 1) * (1 - n * cos(p) / sqrt(n * n + sin(p) ** 2))


def mode(n, p):
    # mu = (-n/2 + it)/(n/2 + it) = exp(i(p - E/2)).
    return n / (2 * tan((p - energy(n, p) / 2) / 2))


def sign_price(n, p):
    t = mode(n, p)
    return sum(n / (n * n / 4 + (t - s) ** 2) for s in (0, 1))


def families():
    goal = 2 * pi + energy(3, K)

    def solve(params, end):
        x = brentq(
            lambda x: sum(energy(1, p) for p in params(x)) - goal, 0, end, xtol=1e-15
        )
        return [(1, p) for p in params(x)]

    return {
        "compact": [(3, K)],
        "opposite_glide": solve(lambda x: (pi, pi + x, K - x), K / 2),
        "same_glide": solve(lambda x: (pi, pi + K / 2 + x, pi + K / 2 - x), pi / 2),
    }


def launch(groups):
    ts = [mode(n, p) for n, p in groups]
    amp = branch.inertia.study.amplitude
    if len(ts) == 1:
        v = np.array([amp(w, ts[0]) for w in WORDS])
    else:
        # Three independent supports [0,5], [8,13], [16,21].
        v = np.zeros(len(WORDS), complex)
        for j, w in enumerate(WORDS):
            if all(0 <= x - 8 * i < 6 for i, x in enumerate(w)):
                v[j] = prod(amp((x,), t) for x, t in zip(w, ts, strict=True))
    return v / np.linalg.norm(v)


def layer(v, sign=False):
    """Even contact layer, or on a separate copy resolve the commuting signs."""
    out = v.copy()
    count = np.zeros(len(v), int)
    for a in range(0, WIDTH, 2):
        i = np.array([j for j, w in enumerate(WORDS) if a in w and a + 1 not in w])
        j = np.array([INDEX[tuple(x + (x == a) for x in WORDS[h])] for h in i])
        left, right = out[i], out[j]
        if sign:
            out[i], out[j] = (left + right) / sqrt(2), (left - right) / sqrt(2)
            count[j] += 1
        else:
            z = (1 + 1j) * (left - right) / 2
            out[i], out[j] = left - z, right + z
    if sign:
        return np.bincount(count, weights=abs(out) ** 2, minlength=4)
    return out


def trial(groups):
    v = launch(groups)
    u = np.ones(len(WORDS)) / sqrt(len(WORDS))
    raw = u[:, None] + v[:, None] * branch.PHASES
    weights = np.sum(abs(raw) ** 2, axis=0)
    shots = raw / np.sqrt(weights)
    a, b, c = [INDEX[tuple(x + h for x in HOME)] for h in range(3)]
    probs = (
        abs(
            np.array(
                [
                    shots[a],
                    shots[c],
                    layer(shots)[b],
                    branch.inertia.sweep(shots.copy(), WORDS, WIDTH)[a],
                ]
            )
        )
        ** 2
    )
    cross = (probs * weights) @ branch.PHASES.conj() / 4
    ratios = cross[1:] / cross[0]
    e = sum(energy(n, p) for n, p in groups)
    k = sum(p for _, p in groups)
    assert (
        np.max(abs(ratios - [exp(2j * k), exp(1j * (k - e / 2)), exp(-1j * e)])) < 1e-12
    )
    dist = layer(v, True)
    assert abs(sum(dist) - 1) < 1e-12
    return dict(
        groups=groups,
        total_phase=e,
        total_momentum=k,
        mode_odd_mean=sum(odd(n, p) for n, p in groups),
        mode_Q=sum(sign_price(n, p) for n, p in groups),
        weights=weights.tolist(),
        probabilities=probs.tolist(),
        reference=float(abs(cross[0])),
        cell=branch.pair(ratios[0]),
        glide=branch.pair(ratios[1]),
        sweep=branch.pair(ratios[2]),
        odd_count=dist.tolist(),
        any_odd=float(1 - dist[0]),
        odd_mean=float(dist @ np.arange(4)),
    )


def read(mounted=False):
    chart = branch.inertia.apparatus(mounted)
    assert len(chart["layers"]) == 7 and branch.inertia.align(chart["priority"])[1] == 0
    y = 1 - cos(K)
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        window=chart["sites"][START : START + WIDTH],
        initial_offsets=list(HOME),
        settings=["1", "-1", "i", "-i"],
        stops=[
            "initial",
            "initial shifted two",
            "even analyser shifted one",
            "seven counts",
        ],
        all_split_Q_floor=8 * y / (3 + sqrt(9 - 4 * y)),
        known_modes_odd_floor=K / 4 - 0.102,
        folded_single_flag_floor=0.75,
        trials={
            name: trial([list(pair) for pair in groups])
            for name, groups in families().items()
        },
    )


if __name__ == "__main__":
    branch.cli(read, __file__)
