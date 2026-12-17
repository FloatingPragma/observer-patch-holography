"""A conditional entropy and a held exterior signal as charges move."""

import json
from functools import cache
from itertools import combinations
from math import log, pi

import numpy as np
from scipy.linalg import expm

from . import electric as e

SHOTS = 2**26
SEED = 202612171202
EPOCHS = (1, 2, 3, 4, 8, 12, 16, 24, 32, 48, 64)
SEATS = (5, 6, 7, 8)
EDGES = tuple(i for i in e.CONTACTS if 2 < i < 10)
DERIV = np.array([-0.5, -0.5, 0.5, 0.5])
STOCKS = tuple(combinations(e.ALL, 4))


def positions(q):
    return [j for j in e.ALL if j not in q]


def check_rank():
    fields = e.archive()["fields_right"]
    stay, swap, hops, *_ = e.process(fields)
    for it, j in enumerate(e.CONTACTS):
        if j in (2, 10):
            continue
        for q in STOCKS:
            ids = [it * e.WIDTH + e.INDEX[h, q] for h in positions(q)]
            assert np.ptp(hops[ids]) == 0
            for rank, ind in enumerate(ids):
                assert e.STATES[stay[ind] % e.WIDTH] == (positions(q)[rank], q)
                k, q2 = e.STATES[swap[ind] % e.WIDTH]
                if q2 != q:
                    assert positions(q2)[rank] == k
                elif j in q:
                    assert k == positions(q)[rank]
                else:
                    other = positions(q).index(k)
                    assert abs(other - rank) == int(positions(q)[rank] in (j, j + 1))
                    assert 2 * hops[ind] == e.DEN


@cache
def observed_gate(d):
    g = pi / 4
    h = np.array([[d, -g], [-g, -d]]) + np.eye(2) * g
    return float(abs(expm(-1j * h)[0, 1]) ** 2)


def steps(q, j, fields):
    if (j in q) == (j + 1 in q):
        return [(q, 1.0)]
    E = fields[j] + sum(t <= j for t in q) - sum(t <= j for t in e.PLUS)
    dq = 1 if j + 1 in q else -1
    new = tuple(sorted(set(q) ^ {j, j + 1}))
    p = observed_gate(((E + dq) ** 2 - E**2) / 216)
    return [(q, 1 - p), (new, p)]


def transition(j, fields):
    # Column stochastic in the charge word. At each word retain the neutral
    # distribution over the zero positions for each primary preparation.
    mat = np.zeros((len(STOCKS), len(STOCKS)))
    averages = []
    for i, q in enumerate(STOCKS):
        for new, p in steps(q, j, fields):
            mat[STOCKS.index(new), i] = p
        if j not in q and j + 1 not in q:
            k = positions(q).index(j)
            averages.append((i, k))
    return mat, averages


def trial():
    fields = e.archive()["fields_right"]
    atlas = {j: transition(j, fields) for j in EDGES}
    data = np.zeros((len(STOCKS), 4, 4))
    start = STOCKS.index(e.PLUS)
    data[start] = np.eye(4)
    results = {}
    for n in range(1, 1 + max(EPOCHS)):
        for j in EDGES:
            if j == 7:
                pre = data[start].copy()
            T, mix = atlas[j]
            for i, k in mix:
                data[i, k : k + 2] = (data[i, k] + data[i, k + 1]) / 2
            data = (T @ data.reshape(len(STOCKS), 16)).reshape(data.shape)
        if n not in EPOCHS:
            continue
        assert np.allclose(data.sum(axis=(0, 1)), 1, rtol=0, atol=1e-12)
        assert np.max(np.ptp(data.sum(axis=1), axis=-1)) < 1e-12
        assert np.max(np.ptp(data.sum(axis=2), axis=-1)) < 1e-12
        assert np.max(abs(pre.sum(axis=0) - data[start].sum(axis=0))) < 1e-12
        base = float(pre[:, 0].sum())
        assert base > 0
        pair = data[start, 2:].sum(axis=0)
        assert np.max(abs(pair - pre[2:].sum(axis=0))) < 1e-12
        flip = 0.5 * pre[:2].sum(axis=0)
        assert np.allclose(pair + 2 * flip, base, atol=1e-12, rtol=0)
        y = pair / base
        u = pair @ DERIV
        assert u > 0 and np.all(np.diff(y) > -1e-12)
        slope = float(data[:, 2:, :].sum(axis=(0, 1)) @ DERIV)
        results[n] = {
            "guard": base,
            "joint_BD": pair.tolist(),
            "joint_AC_flip": flip.tolist(),
            "fair_transfer": {
                "BD": u,
                "AC_flip": float(flip @ DERIV),
                "relative": u / base,
                "entropy_nats": u * log(2),
                "pulse": u * pi / 4,
            },
            "C_to_A": float(pair[1] - pair[0]),
            "B_to_D": float(pair[3] - pair[2]),
            "terminal_D_only": float(u / 2 * log(3)),
            "all_rank_response": slope,
        }
    return results


def sample(results):
    rng = np.random.default_rng(SEED)
    shots = {}
    for n in (1, 2, 4, 8, 16):
        z = results[n]
        tests = {}
        for key, prob in (("C", "joint_AC_flip"), ("D", "joint_BD")):
            vals = np.array(z[prob]).reshape(2, 2).mean(axis=1)
            tests[key] = [int(rng.binomial(SHOTS, v)) for v in vals]
        d = (tests["D"][1] - tests["D"][0]) / SHOTS
        predict = -2 * (tests["C"][1] - tests["C"][0]) / SHOTS
        tests.update(D_rate=d, forecast_from_C=predict)
        assert abs(predict - d) < 6 * 0.0004
        shots[n] = tests
    return shots


def build():
    check_rank()
    results = trial()
    return {
        "manifest": e.s.stream.PIN,
        "seed": SEED,
        "attempts": SHOTS,
        "order": "C A B D",
        "responses": results,
        "samples": sample(results),
    }


if __name__ == "__main__":
    print(json.dumps(build(), indent=2))
