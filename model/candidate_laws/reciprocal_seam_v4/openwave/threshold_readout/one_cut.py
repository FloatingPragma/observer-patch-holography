"""All delays from one pair of holders, with a single pulse and terminal probe."""

import numpy as np

from . import nine_scale as t

s = t.s
VECTORS = {
    "N": (
        [-6, 11, -14, 18, -21, 21, -20, 16, -14, 10, -6],
        [0, -1, 0, 0, 0, 0, 0, 0, 1, 1, 2, 2, 3, 3],
    ),
    "P": ([1, -2, 2, -3, 2, -2], [1, -2, 2, -2, 2, -1, 0, 2, -2]),
}


def trial(c, steps):
    g = s.Guide()
    keep = np.repeat(g.data[0][:, 9] == c, 5)
    cut = np.repeat(g.data[-1][:, 3], 5)[keep]
    v = t.m.bank(c)[0][keep]
    sweep = [g.layer(links)[keep][:, keep] for links in t.m.LAYERS]
    x = v[:, None] * np.exp(1j * cut[:, None] * np.r_[t.THETA, -t.THETA])
    reports = []
    for _ in range(steps):
        for u in sweep:
            x = u @ x
        reports.append(t.m.record(cut @ (abs(x) ** 2)))
    return reports


def read(mounted=False):
    rows = {
        key: trial(c, 2 * len(vec[1]) - 1)
        for (key, vec), c in zip(VECTORS.items(), (4, 5), strict=True)
    }
    return dict(**s.wiring(mounted), cut=3, unit=s.UNIT, **rows)


def slopes(row):
    x = np.asarray(row) / s.UNIT
    return np.rint((x[:, :9] - x[:, 9:]) @ t.W * s.UNIT).astype(np.int64)


def blocks(a, n):
    """Gram, multiplication by x and the stable localizing polynomial 4−x²."""

    # r_k is the integral of U_(k-1)(x/2). Use r_0=0, r_(-1)=-r_1.
    def r(k):
        if k == 0:
            return 0
        return a[k - 1] if k > 0 else -a[0]

    def prod(i, j):
        return sum(r(k + 1) for k in range(abs(i - j), i + j + 1, 2))

    def pair(i, j):
        p = abs(i - j)
        return (
            prod(i, j),
            prod(i + 1, j) + (prod(i - 1, j) if i else 0),
            r(p + 1) - r(p - 1) - r(i + j + 3) + r(i + j + 1),
        )

    return np.array([[pair(i, j) for j in range(n)] for i in range(n)]).transpose(
        2, 0, 1
    )


verify = s.replay("N", "P")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
