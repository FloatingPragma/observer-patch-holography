"""Fork 204. Read an exchange independently, predict and test both echo ports."""

import json
from fractions import Fraction as F
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..sky import sky

HERE = Path(__file__).resolve().parent
# D B A C H J. Each row lists the triple starting from its input site.
ARMS = ((2, 1, 0), (3, 4, 5))
GATES = ((1, 0), (3, 4))
WORDS = ("0", "001", "0101001", "01", "0001011", "0011", "0001")
SEED = 202612171223
N = 2**22
QS = (0.25, 0.5, 0.75)
TOL = 1e-12


def exact(word):
    # Gaussian integer numerator per home, common denominator doubles at each visit.
    a = [(1, 0), (0, 0), (0, 0)]
    for j in map(int, word):
        (x, y), (u, v) = a[j : j + 2]
        a = [(2 * s, 2 * t) for s, t in a]
        a[j : j + 2] = [(x + y + u - v, y - x + u + v), (u + v + x - y, v - u + x + y)]
    n = 4 ** len(word)
    p = [F(x * x + y * y, n) for x, y in a]
    assert sum(p) == 1
    x, y = a[0]
    u, v = a[1]
    r = F(2 * (x * u + y * v), n) + p[2]
    return r, 2 * p[0] * p[1] + p[2] ** 2


def bank(word):
    # Each pulse is one scheduled isolated comparison on the enrolled path.
    return tuple(edges[int(j)] for j in word for edges in GATES)


def meter(word, side):
    # Two untouched helpers from the empty opposite triple, one spectator.
    i, j, k = ARMS[side]
    f, g, h = ARMS[1 - side]
    pre = tuple(GATES[side][int(x)] for x in word)
    perm = sky.permutation([i, j, f, g, k, h])
    read, plus, minus = sky.analysis(0, "X")
    out = sky.product(pre + perm + read)[:, i]
    p = abs(out) ** 2
    assert p[5] < TOL
    return np.array([p[plus].sum(), p[minus].sum(), p[4]])


def trial(word):
    r, sharp = exact(word)
    mr = [meter(word, i) for i in range(2)]
    for a, b, c in mr:
        assert abs(a - b + c - float(r)) < TOL
    assert np.max(abs(mr[0] - mr[1])) < TOL
    pre = bank(word)
    back = tuple(k for k in reversed(pre) for _ in range(3))
    swap = (1, 1, 3, 3)
    after = swap + back + sky.ROUTE
    echo = sky.product(pre + after)[:, 2:4]
    phase = np.exp(-1j * (len(pre) + len(after)) / 108)
    assert np.max(abs(echo[:2] - phase * float(r) * np.eye(2))) < TOL
    assert np.max(abs(echo[2:4, 0])) < TOL and np.max(abs(echo[4:, 1])) < TOL
    assert np.max(abs(echo[4:, 0][::-1] - echo[2:4, 1])) < TOL
    # No echo on an inside primary. Both receiver seats vacate.
    inside = abs(sky.product(sky.ROUTE)[:, :2]) ** 2
    assert np.max(abs(inside[:4])) < TOL
    # On separate copies, mark each position just after U.
    marked = (abs(sky.product(after)) ** 2) @ (abs(sky.product(pre)[:, 2:4]) ** 2)
    assert np.max(abs(marked[:2] - float(sharp) * np.eye(2))) < TOL
    return mr, abs(echo) ** 2, inside, marked


def sample(rng, weights):
    p = np.array(weights, copy=True)
    p[p < TOL] = 0
    return rng.multinomial(N, p / p.sum())


def run():
    source = sky.registration()
    rng = np.random.default_rng(SEED)
    out = {}
    # For each word, two signed bounded means and 12 Bernoulli returns.
    k = len(WORDS) * (2 + len(QS) * 4)
    alpha = 1e-6
    eps = sqrt(log(2 * k / alpha) / (2 * N))
    worst = 0.0
    for w in WORDS:
        r, sharp = exact(w)
        m, p, inside, marked = trial(w)
        counts = [sample(rng, v) for v in m]
        observed = 1 - 2 * np.array([row[1] for row in counts]) / N
        assert np.max(abs(observed - float(r))) <= 2 * eps
        measured = float(observed.mean())
        banks = {}
        for q in QS:
            held = []
            for i in range(2):
                # No message-dependent selection. Both unoccupied input cases retained.
                blank = (1 - q) * inside.mean(axis=1)
                hits = sample(rng, q * p[:, i] + blank)
                marks = sample(rng, q * marked[:, i] + blank)
                assert hits[1 - i] == marks[1 - i] == 0
                assert abs(hits[i] / N - q * float(r**2)) <= eps
                assert abs(marks[i] / N - q * float(sharp)) <= eps
                error = abs(hits[i] / N - q * measured**2)
                assert error <= eps * (1 + 4 * q)
                worst = max(worst, error)
                held.append({"all": hits.tolist(), "marked": marks.tolist()})
            banks[str(q)] = {"prediction": q * measured**2, "A_C": held}
        out[w] = {
            "r": str(r),
            "return": str(r**2),
            "marked": str(sharp),
            "plus_minus_spectator": [row.tolist() for row in counts],
            "six_seat_probabilities_A_C": np.round(p.T, 12).tolist(),
            "banks": banks,
        }
    return {
        "source": source,
        "permutation": sky.ROUTE,
        "triple_indices": ARMS,
        "N": N,
        "seed": SEED,
        "family_error": alpha,
        "epsilon": eps,
        "largest_prediction_error": worst,
        "rows": out,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
