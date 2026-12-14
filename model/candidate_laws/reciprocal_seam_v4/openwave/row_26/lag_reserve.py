"""How much entropy can undisturbed signs and finite sign histories miss?"""

from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path

import numpy as np
from sympy import Matrix

from . import branch_bounds, cost_history as c, reserve

OUT = Path(__file__).with_suffix(".json")
SETTINGS = [
    (i, k // 2, 1 + 2 * (k % 2) + (k // 2) % 2) for i in (1, 3) for k in range(2, 8)
]
TRIPLE = ((1, 2, 3), (3, 2, 3), (3, 3, 2))
UNIT = 10**10


def row(rho):
    a, b = (c.record(rho, i) for i in (1, 3))
    return np.r_[
        rho.trace().real, a[0, 0], b[1, 0], a[1, 0], a[2:].ravel(), b[2:].ravel()
    ]


def cols(settings):
    return [0, 1, 2, 3] + [
        4 + 2 * SETTINGS.index(i) + j for i in settings for j in range(2)
    ]


def probes():
    basis = list(c.basis(2))
    raw = 512 * np.stack([row(v) for v in basis])
    assert np.array_equal(raw, raw.round())
    matrix = Matrix(raw.astype(int).tolist())
    two = matrix[:, cols([k for k in SETTINGS if k[1] <= 2])]
    assert two.rank() == 8
    for u in two.T.nullspace():
        den = lcm(*(int(z.q) for z in u))
        weights = [int(den * z) for z in u]
        assert max(map(abs, weights)) < 2**26
        y = sum(k * x for k, x in zip(weights, basis, strict=True))
        for rho in (y, c.step(y, 0)):
            for side in (0, 4):
                s = np.arange(32).reshape((2,) * 5).swapaxes(0, side).reshape(2, -1)
                assert not sum(rho[np.ix_(i, i)] for i in s).any()
    return matrix


def lines():
    data = branch_bounds.read()
    vec = np.array([w["v"] for w in data["witness"]]) @ np.array([1, 1j])
    vec = vec / np.linalg.norm(vec, axis=1)[:, None]
    basis = np.zeros((10, 32), complex)
    basis[:, [i for i in range(32) if i.bit_count() == 2]] = vec
    readings = np.stack([row(np.outer(u, u.conj())) for u in basis])
    phase = (
        np.array([w["z"] for w in data["witness"]])
        @ np.array([1, 1j])
        / data["witness_unit"]
    )
    alpha, beta = c.ns.src.o.coefficients()
    d = np.array(data["ranks"])
    p = (alpha / 4 + (beta * phase / (1.5 - 0.5j) ** 2).real) * np.array(
        [{21: 6, 15: 2, 24: 4}[r] for r in d]
    )
    assert abs(p.sum() - 1) < 1e-11
    return p / p.sum(), d, readings


def packed(x):
    return np.rint(np.array(x) * UNIT).astype(int).tolist()


def read():
    raw = reserve.OUT.read_bytes()
    prior = json.loads(raw)
    matrix = probes()
    p, d, full = lines()

    def score(settings):
        select = cols(settings)
        rank = matrix[:, select].rank()
        R = full[:, select]
        if rank == 10:
            gain, q = 0, p
        else:
            # Remove redundant columns using the exact rank including normalization.
            u, s, _ = np.linalg.svd(
                R[:, 1:] - R[:, 1:].mean(axis=0), full_matrices=False
            )
            assert s[rank - 2] > 0.001 and max(s[rank - 1 :], default=0) < 1e-8
            gain, q = reserve.optimize(p, d, u[:, : rank - 1])
        assert max(abs((q - p) @ R)) < 1e-9 and min(q) > 0.001
        singular = np.linalg.svd(R, compute_uv=False)
        assert singular[rank - 1] > 0.005
        return dict(rank=rank, extra_nats=packed(gain), rival=packed(q))

    trials = [score([s for s in SETTINGS if s[1] <= n]) for n in range(4)]
    best = []
    for size in (1, 2):
        rows = [(score(combo), combo) for combo in combinations(SETTINGS, size)]
        result, chosen = min(rows, key=lambda t: t[0]["extra_nats"])
        assert result["extra_nats"] > UNIT * 0.00321
        best.append(
            dict(size=size, trials=len(rows), best=list(map(list, chosen)), **result)
        )
    assert score(TRIPLE)["rank"] == 10
    decoder = np.linalg.solve(full[:, cols(TRIPLE)], -np.log(p / d))
    assert sum(abs(decoder[1:])) < 57.12
    assert abs(trials[2]["extra_nats"] - prior["inputs"]["reset"]["min_slack"]) <= 1
    return dict(
        reserve_sha256=sha256(raw).hexdigest(),
        chart=prior["chart"],
        scale=UNIT,
        allowance=prior["allowance"],
        reference=packed(p),
        through_lag=trials,
        extra_settings=best,
        complete=list(map(list, TRIPLE)),
        modular_score=packed(decoder),
        physical_slack=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
