"""Fixed-volume statistical responses in a three-parameter family of exterior reports."""

import json
from itertools import product

from flint import arb, arb_mat, ctx
import numpy as np

from .read import C, WORDS, HERE, conditional

# Orthogonal contrast subspace of the four exterior probes.
BASIS = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / 2
AXES = range(3)
IDX = list(product(AXES, repeat=3))


def tensor(c, gap, p):
    """Compute metric and cubic by summing the possible outside answers only."""
    sign = [tuple(int(x) for x in row) for row in WORDS]
    score = (WORDS @ BASIS).astype(int).tolist()
    weights = []
    for y in sign:
        w = []
        for route in (0, 1):
            v = arb(1) / 16
            for i, s in enumerate(y):
                if (i < 2 + gap) != route:
                    v *= 1 + c * s
            w.append(v)
        weights.append((1 - p) * w[0] + p * w[1])
    mu = [sum(w * z[i] for w, z in zip(weights, score, strict=True)) for i in AXES]
    v = [[z[i] - mu[i] for i in AXES] for z in score]

    def moment(ix):
        out = arb(0)
        for prob, z in zip(weights, v, strict=True):
            y = prob
            for j in ix:
                y = y * z[j]
            out += y
        return out

    g = arb_mat([[moment((i, j)) for j in AXES] for i in AXES])
    if not (g[0, 0] > 0 and g[0, 0] * g[1, 1] - g[1, 0] * g[1, 0] > 0 and g.det() > 0):
        raise ValueError("singular metric")
    return g, {a: moment(a) for a in IDX}


def curvature(c, gap, p):
    metric, cubic = tensor(c, gap, p)
    inv = metric.inv()
    # For the Hessian metric the two contractions differ by 4R.
    return (
        sum(
            cubic[i, j, k]
            * cubic[r, m, n]
            * inv[k, n]
            * (inv[i, r] * inv[j, m] - inv[i, j] * inv[r, m])
            for i, j, k in IDX
            for r, m, n in IDX
        )
        / 4
    )


def check(c, gap, p):
    """Independent Euclidean Gauss equation for the square-root probability surface."""
    a, b = conditional(gap, c)
    prob = (1 - p) * a + p * b
    X = WORDS @ BASIS
    X = X - prob @ X
    g = (X.T * prob) @ X
    s = np.sqrt(prob)[:, None] * X
    h = np.linalg.inv(g)
    Q = np.eye(len(prob)) - s @ h @ s.T
    H = np.sqrt(prob)[:, None, None] * (X[:, :, None] * X[:, None, :] / 2 - g)
    L = np.einsum("iab,ab->i", H, h)
    return L @ Q @ L - np.einsum("ij,iab,jcd,ac,bd->", Q, H, H, h, h)


def scaled(g, z):
    """Minus scalar derivative per unit gap. See the separate symbolic check."""
    if g == 0:
        return arb(0)
    if g == 2:
        return 867 * z * (1 - z) * (1 - z) * (34 + z) / (4 * (17 - z) ** 4)
    poly = (
        789 * z**6
        - 9874 * z**5
        + 55923 * z**4
        - 301270 * z**3
        + 1344250 * z**2
        - 3081250 * z
        + 3125000
    )
    return 150 * z * poly / ((5 - z) ** 4 * (100 - 17 * z) ** 3)


def run():
    data = {}
    with ctx.workprec(256):
        for label, c, cf in (
            ("outside", 2 * (1 / arb(3).sqrt()).asin() / arb.pi(), C),
            ("contrast", arb(1), 1.0),
        ):
            rows = []
            for gap in range(3):
                p = arb(4**gap) / (1 + 4**gap)
                g, _ = tensor(c, gap, p)
                scalar = curvature(c, gap, p)
                # The slope is computed independently below by rational differentiation.
                x = float(p)
                est = check(cf, gap, x)
                np.testing.assert_allclose(est, float(scalar), atol=1e-11)
                eps = 1e-5
                fd = (check(cf, gap, x + eps) - check(cf, gap, x - eps)) / (2 * eps)
                slope = -gap * scaled(gap, c * c)
                np.testing.assert_allclose(fd, float(slope), atol=1e-8, rtol=0)
                rows.append(
                    dict(
                        g=gap,
                        scalar=scalar.str(14),
                        slope=slope.str(14),
                        gauss=float(est),
                        slope_check=float(fd),
                        metric=[[float(g[i, j]) for j in AXES] for i in AXES],
                    )
                )
            data[label] = rows
    return data


if __name__ == "__main__":
    report = run()
    (HERE / "ruler.json").write_text(
        json.dumps(report, indent=1, allow_nan=False) + "\n"
    )
