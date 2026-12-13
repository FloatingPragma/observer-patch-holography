"""Can the terminal readings be compared using only local number tests?"""

import json
import mpmath as mp
import numpy as np
from . import read as r

# Chosen by column pivoting. These are sufficient examples.
SETS = {
    2: ([6, 10, 11], [24, 10, 17, 15, 11, 13]),
    3: ([18, 13, 14, 0, 8, 16, 20, 5], [24, 4, 16, 13, 14, 0, 8, 1, 20, 3, 18]),
}


def block(z):
    a, b = r.grid(z.apply(mp.re), r.GRID), r.grid(z.apply(mp.im), r.GRID)
    return np.block([[a, -b], [b, a]])


def check(T, X):
    k = T.shape[0]
    assert r.norm(X) < 10**12 * r.GRID
    assert r.norm(T @ X - r.GRID**2 * np.eye(k, dtype=object)) < r.GRID**2 // 10**48


def rows(z, pick):
    return mp.matrix([[z[i, j] for j in range(z.cols)] for i in pick])


def certify(c, K, S, H, L, n):
    a = mp.matrix([[K[i, j] for j in S] for i in S])
    h = mp.matrix([[K[i, j] for j in H] for i in S])
    g = a + 2 * mp.eye(len(S))
    inv = g**-1
    check(block(g), block(inv))
    lead = next(x for x in L if x[0] == (6 if n == 2 else 0))
    cols = {}
    for j in [114, 130, 163, 71]:
        q, p = list(r.response(c, lead, S, j, 3 if j == 163 else -3, n))[-1]
        cols[j] = (a * mp.matrix(q.tolist()) + 1j * mp.matrix(p.tolist())) / 9**n

    def table(mask):
        rhs = mp.matrix(
            [
                [h[i, j] for j in range(h.cols)] + [cols[k][i] for k in mask]
                for i in range(h.rows)
            ]
        )
        proposed = inv * rhs
        assert (
            r.norm(block(g) @ block(proposed) - block(rhs) * r.GRID)
            < r.GRID**2 // 10**55
        )
        assert r.norm(block(proposed)) < 10 * r.GRID
        return proposed

    steering = table([])
    owners = sorted({x[2] for x in L})
    for owner in owners:
        b = rows(steering, [i for i, x in enumerate(L) if x[2] == owner])
        check(block(b), block(b.H * (b * b.H) ** -1))
    records = []
    for faces, mask in zip(SETS[n], [[71], [114, 130, 163, 71]], strict=True):
        t = rows(table(mask), [S.index(f) for f in faces])
        assert t.rows == t.cols
        recover = t**-1
        check(block(t), block(recover))
        v = recover[t.rows - 1, :]
        ratio = 4 / (18 * mp.norm(v) ** 2)
        records.append(
            dict(
                cancel=mask[:-1],
                faces=faces,
                owners=sorted({x[2] for x in L if x[0] in faces}),
                ratio=float(mp.nstr(ratio, 10)),
            )
        )
    return dict(age=n, distinct_owners=len(owners), examples=records)


def record():
    data = json.loads((r.HERE / "record.json").read_bytes())
    edges, _, inc = r.G.setup()
    c = inc.astype(object)
    g = c.T @ c
    out = []
    with mp.workdps(120):
        K = mp.matrix(r.root(g).tolist()) / r.SCALE - 1j * mp.matrix(g.tolist()) / 6
        for item in data["stations"]:
            n = item["age"]
            active, S, L = r.patch(inc, edges, n)
            assert L == item["listeners"]
            out.append(certify(c, K, S, sorted(set(active) - set(S)), L, n))
    return dict(
        quiet_sha256=r.G.ray.marker.digest(r.HERE / "record.json"),
        manifest=data["manifest"],
        rows=out,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
