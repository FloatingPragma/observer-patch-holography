"""Compare a transported and a local pilot reference on the same two launches."""

import json
from fractions import Fraction as F
from functools import cache
from math import asin, sqrt

import numpy as np

from ..sky import balls, sky
from ..skyboost import double, filters
from ..skysource import paired
from . import axial

SEED = 202612171316
N = 1 << 26
Q = 0.5
AXES = ("0", "X+", "X-", "Y+", "Y-", "Z+", "Z-", "XY", "XZ", "YZ")
ROTATE_I = "00" + filters.HALF + "00" + filters.HALF
ROTATE = (ROTATE_I, ROTATE_I + "00", filters.MINUS_Y_HALF, filters.MINUS_Y_HALF[:-2])
SIGMA = np.stack([sky.EYE, *sky.PAULI])
G = np.diag([1, -1, -1, -1])
WEIGHTS = np.array([3, -1, -1, -1])
TOL = 3e-12


def check(a, b):
    assert np.max(abs(np.asarray(a) - np.asarray(b))) < TOL


def rat(x):
    f = F(float(x)).limit_denominator(1 << 21)
    check(float(f), x)
    return str(f)


def effect(v):
    return v.conj().T @ v


@cache
def instrument(f, timing, setting):
    """DB signal, AC pilot. Norm differences register all rejected amplitudes."""
    ports, occ, turns = double.apparatus()
    v = np.eye(len(occ), dtype=complex)[:, ports]
    misses = []
    details = []

    def word(code, start):
        nonlocal v
        before = effect(v)
        for c in code:
            if c in "hj":
                mask = occ[:, start + 2 + int(c == "j")]
                details.append(effect(v[mask]))
                v[mask] = 0
            else:
                v = turns[start + int(c)] @ v
        misses.append(before - effect(v))

    def park(edges):
        nonlocal v
        for k in edges:
            v = turns[k] @ v

    word(ROTATE[setting] if timing == "before" else "", 2)
    word(f.code, 2)
    park(double.PARK)
    word(f.code, 0)
    park(double.PARK[::-1])
    word(ROTATE[setting] if timing == "after" else "", 2)
    reduced = v[ports]
    # The final BA interleave and joint comparison are included in spectrum.
    op = f.target
    pilot = {
        "before": op @ SIGMA[setting] / 2,
        "after": SIGMA[setting] @ op / 2,
        "plain": op,
    }[timing]
    expected = np.kron(op, pilot)
    phase = np.vdot(expected, reduced) / np.vdot(expected, expected)
    check(abs(phase), 1)
    check(reduced, phase * expected)
    outcomes = reduced.conj().T @ paired.spectrum() @ reduced
    check(outcomes.sum(axis=0), effect(v))
    check(sum(misses), sum(details, np.zeros((4, 4))))
    check(sum(misses) + outcomes.sum(axis=0), np.eye(4))
    return np.stack([*misses, *outcomes]), np.asarray(details).reshape(-1, 4, 4)


def law(correlation=0):
    """Same signed launch frequencies, different correlations. No X herald."""
    weights = np.array([1, 1, 13, 1])
    flip = np.array([[1, -1], [-1, 1]])
    label = np.outer(weights, weights)
    label[:2, 2:] += correlation * flip
    label[2:, :2] += correlation * flip
    assert min(label.ravel()) >= 0
    assert np.all(label.sum(axis=0) == 16 * weights)
    assert np.all(label.sum(axis=1) == 16 * weights)
    poles = [sky.prepare(a, s)[2:4] for a in "YZ" for s in (1, -1)]
    pair = np.zeros((4, 4), complex)
    for (i, j), w in np.ndenumerate(label):
        vec = np.kron(poles[i], poles[j])
        pair += w * np.outer(vec, vec.conj()) / 256
    return pair


def moments(pair):
    s = np.array([[np.trace(np.kron(a, b) @ pair).real for a in SIGMA] for b in SIGMA])
    return Q * (s + s.T) / 2


def prob(ops, pair):
    return Q * np.einsum("kij,ji->k", ops, pair).real


def rates(f, timing, axis, pair):
    out = np.r_[1 - Q, prob(instrument(f, timing, axis)[0], pair)]
    check(out.sum(), 1)
    assert out.min() > -TOL
    return np.where(abs(out) < 1e-14, 0, out)


def middle(data):
    return data[..., -3:-1].sum(axis=-1)


def comparison(f, timing, pair):
    table = np.stack([rates(f, timing, j, pair) for j in range(4)])
    return table, 4 * (WEIGHTS @ middle(table)) / float(f.gain) ** 2


def sample(rng, table, d, times=N):
    # A single bank counts each spare preparation before asking the BD guard.
    spare = double.spare()
    counts = []
    for row in table:
        weights = np.r_[spare["misses"], spare["ready"] * row]
        counts.append(rng.multinomial(times, weights / weights.sum()).tolist())
    x = middle(np.array(counts)) / times
    score = 4 * WEIGHTS @ x / (spare["ready"] * d * d)
    return {"counts": counts, "observed": float(score)}


def test_bank(f, pair):
    s = moments(pair)
    n = np.array(list(map(float, f.normal)))
    invariant = np.trace(G @ s)
    direct = rates(f, "plain", 0, pair)
    pre, carried = comparison(f, "before", pair)
    post, local = comparison(f, "after", pair)
    d2 = float(f.gain) ** 2
    check(carried, invariant - s[0, 0])
    check(local, invariant - n @ s @ n)
    check(4 * middle(direct) / d2, invariant)
    check(direct[-4:].sum() / d2, n @ s @ n)
    check(4 * middle(post).sum(), direct[-4:].sum())
    check(pre[:, -3:-1].sum(axis=1)[0] * 4, middle(direct))
    return direct, pre, post, carried, local


def shell():
    r = 3 / 4
    dr = 3 * sqrt(1 - r * r) * balls.cap(asin(r)) / (4 * Q * r * r)
    j = np.array([1.0, 0, 0, r])
    dj = np.array([0.0, 0, 0, dr])
    change = -np.outer(j, j) + Q * (np.outer(j, dj) + np.outer(dj, j))
    tensor = np.trace(G @ change) * G - change
    forecasts = []
    for f in filters.survey(True):
        n = np.array(list(map(float, f.normal)))
        forecasts.append(float(n @ tensor @ n))
    check(forecasts[0], r * r - 2 * Q * r * dr)
    return {"dr_dp": dr, "carried": forecasts[0], "local": forecasts}


def run():
    rng = np.random.default_rng(SEED)
    setup = paired.entrance()
    result = {}
    pair = law()
    for name, f in zip(AXES, filters.survey(True), strict=True):
        filters.certify(f)
        direct, before, after, carried, local = test_bank(f, pair)
        result[name] = {
            "word": f.code,
            "normal": [str(x) for x in f.normal],
            "d": str(f.gain),
            "plain": [rat(x) for x in direct],
            "before_middle": [rat(x) for x in middle(before)],
            "after_middle": [rat(x) for x in middle(after)],
            "carried": rat(carried),
            "local": rat(local),
            "before": sample(rng, before, float(f.gain)),
            "after": sample(rng, after, float(f.gain)),
        }
    return {
        "source": setup,
        "spare": double.spare(),
        "seed": SEED,
        "N": N,
        "rotations": ROTATE,
        "q": Q,
        "survey": result,
        "fixed_volume": shell(),
        "alternatives": alternative(rng),
    }


def alternative(rng):
    plus, minus = law(1), law(-1)
    delta = moments(plus) - moments(minus)
    test = np.zeros((4, 4))
    test[2, 3] = test[3, 2] = 1 / 64
    check(delta, test)
    out = {}
    for name, f in zip(AXES, filters.survey(True), strict=True):
        p = test_bank(f, plus)
        m = test_bank(f, minus)
        check(p[3], m[3])
        check(middle(p[0]), middle(m[0]))
        if name != "YZ":
            check(p[0], m[0])
            check(p[4], m[4])
        if name in AXES[:7]:
            ops = instrument(f, "plain", 0)[1]
            if len(ops):
                check(prob(ops, plus), prob(ops, minus))
        if name == "YZ":
            out["held"] = {
                "pass": [rat(row[0][-4:].sum()) for row in (p, m)],
                "local": [rat(row[4]) for row in (p, m)],
                "plus": axial.trial(plus, Q, rng),
                "minus": axial.trial(minus, Q, rng),
            }
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
