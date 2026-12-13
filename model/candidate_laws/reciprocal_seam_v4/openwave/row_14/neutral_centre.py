"""Central charge on the compact sign report with and without a neutral reading."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from . import centre
from ..row_15 import neutral_escape as n

e = n.a.e


def read(mounted=False):
    _, words, x, *_ = next(e.stops(mounted, "release", (20,)))
    data = e.m.sector(12)[0]
    groups = n.neutral.sectors(data)
    cuts = data[-1]
    mask = ((cuts**2).sum(1) == 12) & (cuts[:, 5] == 0) & (words[:, 5:7] == 1).all(1)
    rows = groups[mask[groups].all(1)]
    assert rows.shape == (4, 6) and mask.sum() == 24
    z = n.a.intact.signal() @ x[rows]
    priors = {"none": z, **{key: p @ z for key, p in n.projectors().items()}}
    priors["unread"] = np.concatenate([priors[key] for key in n.projectors()])
    q = centre.detectors(words)[0]["fair1"][rows]
    count = (words[rows][:, :, [4, 7]] == 5).sum(2)
    score = (5 - 4 * count) / 6
    records = {}
    for key, y in priors.items():
        charge = np.tile(q, (len(y) // 4, 1))

        def bank(v):
            return e.tomography(v.reshape(-1, 6))

        # Coin with probability (2+Q1/e)/4 on a hit. Zero on a miss.
        yes = bank(np.sqrt((2 + charge) / 4)[:, :, None] * y)
        if key != "none":
            alt = (
                bank(np.sqrt((2 + score) / 4)[:, :, None] * z)
                if key == "unread"
                else bank(np.sqrt((2 + score) / 4)[:, :, None] * y)
            )
            assert max(abs(np.subtract(yes, alt))) <= 1
        records[key] = dict(hits=bank(y), core=yes)
    return dict(
        manifest=e.m.source(mounted)[0]["manifest_sha256"],
        **e.m.route(12, mounted),
        count=20,
        unit=10**12,
        trials=records,
    )


def matrix(y):
    assert len(y) == 36 and all(type(x) is int and 0 <= x <= 10**12 for x in y)
    z = sp.diag(*[2 * x for x in y[:6]])
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        s = y[i] + y[j]
        z[i, j] = 2 * y[6 + 2 * k] - s + sp.I * (s - 2 * y[7 + 2 * k])
        z[j, i] = sp.conjugate(z[i, j])
    return z


def positive(x):
    for j in range(1, x.rows + 1):
        assert x[:j, :j].det(method="domain-ge") > 0


def verify(actual, saved):
    prior = json.loads(Path(n.__file__).with_suffix(".json").read_bytes())
    for key in ("manifest", "holders", "unit", "count", "layers", "priorities"):
        assert actual[key] == saved[key] == prior[key]
    for key, row in saved["trials"].items():
        for name in ("hits", "core"):
            assert max(abs(np.subtract(row[name], actual["trials"][key][name]))) <= 1
        reference = prior["trials"]["unread" if key == "none" else key]["compact"][
            "free"
        ]
        assert max(abs(np.subtract(row["hits"], reference))) <= 1

    def forms(key):
        a = saved["trials"][key]
        h = matrix(a["hits"])
        return h, 4 * matrix(a["core"]) - 2 * h

    for key, n_min, p_min, rate in [("unread", 122, 13, 3), ("0", 35, 7, 1)]:
        h, x = forms(key)
        for i, low in [(slice(3), n_min), (slice(3, 6), p_min)]:
            positive(h[i, i] - rate * 2 * 10**6 * sp.eye(3))
            positive(1000 * x[i, i] - low * h[i, i])
    for key, vec, bound in [
        ("none", [0, 0, 0, 1, 4 + sp.I, -3 - 4 * sp.I], 8),
        ("1", [-1, 1, -sp.I, 0, 0, 0], 70),
        ("unread", [-1, 1 - 2 * sp.I, 1 + sp.I, 0, 3 - 2 * sp.I, -2 + sp.I], 34),
    ]:
        h, x = forms(key)
        z = sp.Matrix(vec)
        assert (z.H @ (1000 * x + bound * h) @ z)[0].expand() < 0


if __name__ == "__main__":
    e.cli(read, __file__, verify=verify)
