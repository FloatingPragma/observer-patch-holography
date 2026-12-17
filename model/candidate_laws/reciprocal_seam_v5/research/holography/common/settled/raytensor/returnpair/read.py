"""Infer geometry without fitting a list of pilot vectors or reading a bearing."""

import json
from hashlib import sha256
from math import sqrt

import numpy as np

from . import experiment as e

A = (3, 10, 0, 1, 5)
AX = np.array([-1.0, 0.0, 1.0])


def box(n, k):
    return np.clip(k / n + AX * (sqrt(32 / (2 * n)) + 2e-10), 0, 1)


def rate(row):
    miss, bad, bins, hits = row
    assert sum(bins) == e.N - miss - bad
    return box(sum(bins), sum(hits))


def receipt():
    data = json.loads((e.HERE / "receipt.json").read_text())
    old = (e.c.HERE / "counts.json").read_bytes()
    assert data["transpose"] == sha256(old).hexdigest()
    assert data["manifest"] == json.loads(old)["registration"]["manifest"]
    assert data["launches"] == e.N
    return data


def measurements(data):
    g = np.empty((8, 8, 3))
    plain = np.empty_like(g)
    d = np.empty((8, 3))
    for row in data["pairs"]:
        i, j = row["i"], row["j"]
        g[i, j] = g[j, i] = 1 - 8 * rate(row["all"])[::-1]
        plain[i, j] = plain[j, i] = 1 - 8 * rate(row["fixed"])[::-1]
        if i == j:
            d[i] = rate(row["fixed"])
    q = np.array([np.ones(3)] + [box(sum(x), x[0]) for x in data["clock"]["services"]])
    return g, plain, d, q


def geometry(data):
    g, _, d, q = measurements(data)
    v = np.sqrt(2 * d)
    c = (q + 1 / q) / 2
    # The function c decreases on 0 < q <= 1.
    words = np.arange(21) % 7
    clocks = np.arange(21) // 7
    i, j = np.ix_(words, words)
    time = abs(clocks[:, None] - clocks[None, :])
    return g[i, j] + v[i] * v[j] * c[time, ::-1]


def check(matrix, anchors):
    # Error bars for the coefficients of every unmeasured entry from anchors.
    mid = matrix[:, :, 1]
    delta = np.max(abs(matrix - mid[:, :, None]), axis=2)
    a = np.ix_(anchors, anchors)
    b = mid[a]
    error = np.linalg.norm(delta[a])
    eigen = np.linalg.eigvalsh(b)
    gap = np.min(abs(eigen)) - error
    assert gap > 0
    out = [k for k in range(len(mid)) if k not in anchors]
    cols = np.ix_(anchors, out)
    x = np.linalg.solve(b, mid[cols])
    pred = x.T @ b @ x
    # Expansion in the fixed fitted coordinates x leaves a Schur residual
    # of at most ||delta_col - delta_anchor x||² / gap.
    da, dc = delta[a], delta[cols]
    y = abs(x)
    bound = dc.T @ y + y.T @ dc + y.T @ da @ y
    e0 = np.linalg.norm(dc + da @ y, axis=0)
    bound += np.outer(e0, e0) / gap + 1e-12
    obs = mid[np.ix_(out, out)]
    err = delta[np.ix_(out, out)]
    upper = np.triu_indices(len(out), 1)
    return {
        "eigen": eigen.tolist(),
        "radius": float(error),
        "pairs": len(upper[0]),
        "max_error": float(abs(pred - obs)[upper].max()),
        "max_bound": float(bound[upper].max()),
        "fraction": float((abs(pred - obs) / (bound + err))[upper].max()),
    }


def summary(data):
    g, plain, d, q = measurements(data)
    static = geometry(data)
    ii, jj = np.triu_indices(7, 1)
    z = static[ii, jj + 7]
    w = static[ii, jj + 14]
    conf = lambda a: [int(sum(a[:, 2] < 1)), int(sum(a[:, 0] > 1))]
    return {
        "chart": check(static, A),
        "spatial": check(g[:7, :7], A[2:]),
        "q": q[:, 1].tolist(),
        "separation": [conf(z), conf(w)],
        "diagonal_error": float(np.max(abs(np.diag(static[:, :, 1]) - 1))),
        "fixed_control": float(np.max(abs(plain[:7, :7, 1] - g[:7, :7, 1]))),
        "horizon_upper": float(np.sqrt(2 * d[-1, -1])),
    }


if __name__ == "__main__":
    print(json.dumps(summary(receipt()), indent=1))
