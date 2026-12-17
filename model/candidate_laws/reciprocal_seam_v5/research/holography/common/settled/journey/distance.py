"""Read guide lengths with a local correction for the measured electric field."""

import json
from itertools import combinations
from math import hypot, pi, sin

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import spsolve

from . import electric as e


def impulse(Q, E, side):
    dq = Q * (1 - 2 * side)
    g = pi / 4
    freq = hypot(g, (2 * E + dq) * dq / 216)
    return (1 - 2 * side) * (2 * (g * sin(freq) / freq) ** 2 - 1)


def instrument(fields):
    # Use native incoming fluxes separately from the recursion on charge and order.
    s = e.s
    order = tuple(j for j in e.CONTACTS if 2 < j < 10)
    z = s.dynamics.Sector(
        [(j, j + 1) for j in order],
        {i: int(i in e.PLUS) + 4 * int(i == 5) for i in e.ALL},
        [fields[j] for j in order],
    )
    assert len(z.words) == e.WIDTH
    mu = np.zeros(e.N)
    for w, links in zip(z.words, z.fluxes, strict=True):
        i = z.owners[w.index(4)]
        q = tuple(h for h, v in zip(z.owners, w, strict=True) if v == 1)
        for j, E in zip(order, links, strict=True):
            if i not in (j, j + 1):
                continue
            pos = e.CONTACTS.index(j) * e.WIDTH + e.INDEX[i, q]
            mu[pos] = impulse(w[z.owners.index(2 * j + 1 - i)], E, i - j)
    return mu


def inverse(g, r, L, M, R):
    return (g - 2 * L - M) / (2 * (1 - r)), (g + 2 * R + M) / (2 * r)


def read(markov, mu, a, b):
    stay, swap, hops, active, levels, _loss = markov
    stop = active & ((levels == a) | (levels == b))
    allowed = np.flatnonzero(~stop)
    prob = hops[allowed] / e.DEN
    P = coo_matrix(
        (
            np.r_[1 - prob, prob],
            (np.tile(allowed, 2), np.r_[stay[allowed], swap[allowed]]),
        ),
        shape=(e.N, e.N),
    ).tocsr()
    rows = {}
    for k in e.c.BIRTH:
        if not a < k < b:
            continue
        start = np.zeros(e.N)
        start[[e.INDEX[v, e.PLUS] for v in (k, k + 1)]] = 0.5
        mass = spsolve(eye(e.N, format="csc") - P.T, start)
        assert mass.min() > -1e-13 and abs(mass[stop].sum() - 1) < 2e-12
        r = mass[stop & (levels == b)].sum()
        g = 1 + mass[active & (levels == k)].sum()
        drift = [
            mass @ (mu * mask * ~stop) for mask in (levels < k, levels == k, levels > k)
        ]
        u, v = inverse(g, r, *drift)
        assert max(abs(u - (k - a)), abs(v - (b - k))) < 2e-11
        plain = inverse(g, r, 0.0, 0.0, 0.0)
        diff = max(abs(plain[0] - (k - a)), abs(plain[1] - (b - k)))
        rows[f"{a}-{b}@{k}"] = {
            "visits": g,
            "exit_right": r,
            "electric_drift": list(map(float, drift)),
            "raw": list(plain),
            "error": diff,
            "corrected": [u, v],
        }
    return rows


def defect(k, a, d, b, h, data):
    def val(left, right):
        return 1 / data[f"{left}-{right}@{k}"]["visits"]

    return val(a, b) - val(d, b) - val(a, h) + val(d, h)


def table():
    raw = e.archive()
    out = {}
    for field in (4, 0, 16):
        tags = {**raw["fields_right"], 9: field}
        markov = e.process(tags)
        monitor = instrument(tags)
        data = {}
        for a, b in combinations(range(2, 11), 2):
            if any(a < k < b for k in e.c.BIRTH):
                data.update(read(markov, monitor, a, b))
        assert len(data) == 30
        out[field] = {
            "trials": data,
            "worst_raw_error": max(v["error"] for v in data.values()),
            "opposite_corners": [
                defect(k, a, d, b, h, data)
                for k, a, d, b, h in ((5, 2, 4, 7, 10), (7, 2, 6, 9, 10))
            ],
        }
    return {"manifest": raw["manifest"], "inputs": out}


if __name__ == "__main__":
    print(json.dumps(table(), indent=2))
