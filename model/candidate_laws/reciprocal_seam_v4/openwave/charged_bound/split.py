"""Independent lower bounds for the price of a split on an open path."""

import argparse
from pathlib import Path
from hashlib import sha256
import json
from math import comb
import numpy as np
from . import bound as b
from . import joint as j


def detector(space, v, sign, lo, hi):
    n = comb(hi - space.lo + 1, 4)
    r = np.flatnonzero(space.x[0, :n] >= lo)
    x = space.x[:, r]
    w = v[r]
    p = abs(w) ** 2
    electric = float((space.cost[r] * p).sum() / b.DEN)
    compact = float(p[x[3] - x[0] < 7].sum())
    gaps = np.diff(x, axis=0)
    d = 2 + 2 * np.count_nonzero(gaps > 1, axis=0)
    is_out = x[3] - x[0] >= 7
    is_rim = x[3] - x[0] == 6
    outer = float((d * is_out + 2 * is_rim) @ p.sum(axis=1))

    odd = float(d @ p.sum(axis=1))
    for k in range(4):
        if k < 3:
            ok = gaps[k] > 1
            m = w[~ok]
            z = abs(m[:, k] - m[:, k + 1]) ** 2
            odd += z.sum()
            outer += z[is_out[~ok]].sum()
            if sign < 0:
                z = 2 * (
                    abs(m[:, [z for z in range(4) if z not in (k, k + 1)]]) ** 2
                ).sum(axis=1)
                odd += z.sum()
                outer += z[is_out[~ok]].sum()
        else:
            ok = x[3] < hi
        y = x[:, ok] - space.lo
        y[k] += 1
        u = b.indices(y)
        z = 2 * (w[ok].conj() * v[u]).sum(axis=1).real
        odd -= z.sum()
        outer -= z[is_out[ok] | (is_rim[ok] & (k == 3))].sum()
    assert odd >= outer - 1e-12 and outer >= -1e-12
    witness = 108 * electric + 4 * outer
    return dict(
        electric=electric,
        guard=float(outer / 2),
        guard_price=float(electric + b.RATE * outer / 7),
        odd=float(odd / 2),
        price=float(electric + b.RATE * odd / 7),
        compact=compact,
        witness=float(witness),
        pass_floor=float(max(0, (15.33 - witness) / 12)),
    )


def trial(k, sign, stops=84):
    _, _, layers, _ = b.setup()
    launch = b.Space(b.CENTER - 6, b.CENTER + 6)
    ground, _ = launch.ground(7, 1)
    space = b.Space(*b.cone(launch.lo, launch.hi, (layers * 12)[:stops]))
    plans = b.layers_for(space, layers)
    phase = np.exp(-1j * space.cost / b.DEN)
    v = np.zeros((space.size, 4, 1), complex)
    v[b.indices(launch.x - space.lo), :, 0] = ground * np.exp(
        1j * (launch.x - b.CENTER).sum(axis=0)[:, None] * k
    )
    lo, hi = launch.lo, launch.hi
    series = [detector(space, v[:, :, 0], sign, lo, hi)]
    for t in range(stops):
        layer = t % 7
        lo, hi = b.cone(lo, hi, [layers[layer]])
        j.apply(v, space, plans[layer], phase, sign, lo, hi)
        series.append(detector(space, v[:, :, 0], sign, lo, hi))
    return series


def graph(limit):
    edges = []
    nodes = [
        (a, middle, c, r)
        for a in range(1, limit)
        for middle in range(1, limit - a)
        for c in range(1, limit - a - middle + 1)
        for r in range(4)
    ]
    lookup = {w: i for i, w in enumerate(nodes)}
    for i, (a, middle, c, r) in enumerate(nodes):
        # Increase the coordinate of a single stock.
        for k in range(4):
            gaps = [a, middle, c]
            if k < 3:
                if gaps[k] == 1:
                    if r == k:
                        edges.append((i, lookup[a, middle, c, r + 1]))
                    continue
                gaps[k] -= 1
            if k:
                gaps[k - 1] += 1
            if sum(gaps) <= limit:
                edges.append((i, lookup[(*gaps, r)]))
    d = np.array(nodes)
    a, middle, c, r = d.T
    costs = a + middle * 4 + c + 8 * (a * (r == 0) + c * (r == 3))
    return d, np.array(edges).T, costs


def proof():
    from scipy.sparse import coo_matrix, diags
    from scipy.sparse.linalg import spsolve, eigsh

    limit = 18
    d, e, c = graph(limit)
    distances = d[:, :3].sum(axis=1)
    out = distances >= 7
    x, y = e[:, out[e].any(axis=0)]
    g = coo_matrix((np.ones(len(x), dtype=int), (x, y)), shape=(len(d), len(d))).tocsr()
    adj = g + g.T
    L = diags(np.asarray(adj.sum(axis=1)).ravel(), dtype=np.int64) - adj

    def certify(w, goal, penalty):
        # All coefficients multiplied by 100. Numerical solve only proposes z.
        use = out if not penalty else np.ones_like(out)
        diagonal = 100 * c + penalty * (~out) - goal
        mat = (w * L + diags(diagonal, dtype=np.int64)).tocsr()[use, :][:, use]
        z = np.rint(spsolve(mat.astype(float), np.full(mat.shape[0], 10**6))).astype(
            np.int64
        )
        assert 0 < z.min() and z.max() < 10**11
        assert abs(mat).sum(axis=1).max() < 10**6 and mat.dtype == np.int64
        residual = mat @ z
        assert residual.min() > 0 and goal < 100 * (limit + 4)
        return dict(rows=len(z), goal=goal, coefficient=w, penalty=penalty)

    proofs = [certify(1211, 1972, 0), certify(400, 1593, 0), certify(400, 1533, 1200)]
    # Explicit trial on indices 512..1552. Triangular centre profile.
    i = np.arange(1, 1024)
    t = np.minimum(i, 1024 - i)
    norm = int(t @ t)
    overlap = int(t[1:] @ t[:-1])
    moved = (d[x, 0] != d[y, 0]) & (d[x, 1] == d[y, 1])
    ratio = overlap / norm
    trans = coo_matrix((moved.astype(float), (x, y)), shape=g.shape).tocsr()
    lap = L + diags(2.0 * (distances == limit)) + (1 - ratio) * (trans + trans.T)
    true = diags(c.astype(float)) + 108 * b.RATE / 7 * lap
    restricted = true.tocsr()[out, :][:, out]
    _, v = eigsh(restricted, k=1, which="SA", tol=1e-11, v0=np.ones(out.sum()))
    a = np.zeros(len(c), np.int64)
    a[out] = np.rint(1e7 * abs(v[:, 0])).astype(np.int64)
    assert a.max() <= 1e7

    # Use Python integers for all extensive sums.
    def total(vec):
        return sum(map(int, vec))

    den = total(a * a) * norm
    electric = total(a * a * c) * norm
    exchange = norm * (
        total((a[x] - a[y]) ** 2) + 2 * total(a[distances == limit] ** 2)
    ) + 2 * (norm - overlap) * total(a[x[moved]] * a[y[moved]])
    # 108g/7 < 97/8.
    assert 100 * (8 * electric + 97 * exchange) < 1978 * 8 * den
    return dict(
        limit=limit,
        certificates=proofs,
        split_trial=dict(
            electric=electric / (108 * den),
            odd=exchange / (2 * den),
            price=(electric / 108 + b.RATE / 7 * exchange) / den,
        ),
    )


def run():
    raw = (Path(__file__).with_name("joint.json")).read_bytes()
    ref = json.loads(raw)
    data, _, _, _ = b.setup()
    assert data["manifest_sha256"] == ref["manifest_sha256"]
    assert b.GUIDE_SHA == ref["guide_sha256"]
    result = proof()
    result.update(
        manifest_sha256=ref["manifest_sha256"],
        guide_sha256=b.GUIDE_SHA,
        joint_sha256=sha256(raw).hexdigest(),
    )
    for name, k, sign, n in (
        ("symmetric", 1, 1, 84),
        ("alternating", 1, -1, 7),
        ("rapid", 3, 1, 7),
    ):
        series = trial(b.KICKS[k], sign, n)
        target = ref["trials"][name]
        p = [s["compact"] for s in series]
        np.testing.assert_allclose(
            p, [target["launch"], *target["direct"][:n]], rtol=0, atol=2e-11
        )
        assert all(s["pass_floor"] <= s["compact"] for s in series)
        result[name] = series
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("checks required")
    result = run()
    out = Path(__file__).with_suffix(".json")
    if args.write:
        out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    b.check(result, json.loads(out.read_bytes()))
    print("Verified", out)
