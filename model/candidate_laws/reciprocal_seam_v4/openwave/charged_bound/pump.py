"""First sweep of the 13-site launch. Local work and a protected aperture."""

import argparse
from pathlib import Path
from hashlib import sha256
import json
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve, eigsh
from . import bound as b

LO, HI = 1019, 1031


def certificate(layers):
    a = b.Space(LO, HI)
    cost = a.cost.ravel()
    moves = []
    for k, (x, y) in enumerate(a.slots):
        moves.extend(
            zip(
                (4 * x[:, None] + np.arange(4)).ravel(),
                (4 * y[:, None] + np.arange(4)).ravel(),
            )
        )
        if k < 3:
            idx = np.flatnonzero(a.x[k] + 1 == a.x[k + 1])
            moves.extend(zip(4 * idx + k, 4 * idx + k + 1))
    x, y = zip(*moves)
    m = coo_matrix(
        (np.ones(len(x), dtype=np.int64), (x, y)), shape=(len(cost), len(cost))
    ).tocsr()
    m = m + m.T
    exits = ((a.x[0] == LO).astype(int) + (a.x[3] == HI)).repeat(4)
    lap = diags(m.sum(axis=0).A.ravel() + exits, dtype=np.int64) - m

    def safe(t):
        return np.array(
            [np.diff(b.cone(i, j, layers[:t]))[0] < 7 for i, j in zip(a.x[0], a.x[3])]
        ).repeat(4)

    out = []
    for t, goal, penalty in [
        (1, 2080, 3000),
        (2, 1813, 3000),
        (3, 1810, 3000),
        (3, 1831, 0),
    ]:
        protected = safe(t)
        use = ~protected if not penalty else np.ones(len(cost), bool)
        # Multiply all price coefficients by 270000.
        diag = 2500 * cost + 27 * (penalty * protected - goal)
        mat = (30280 * lap + diags(diag, dtype=np.int64)).tocsr()[use, :][:, use]
        assert mat.dtype == np.int64 and abs(mat).sum(axis=1).max() < 10**7
        z = np.rint(
            spsolve(mat.astype(float), np.full(len(mat.indptr) - 1, 10**7))
        ).astype(np.int64)
        assert 0 < z.min() and z.max() < 10**10 and (mat @ z).min() > 0
        out.append(
            dict(
                count=t,
                protected=int(protected.sum()),
                rows=len(z),
                goal=goal,
                penalty=penalty,
            )
        )
    # At count four the same reach criterion admits a cheap source.
    use = ~safe(4)
    mat = (b.RATE / 7 * lap + diags(cost / b.DEN)).tocsr()[use, :][:, use]
    _, v = eigsh(mat, k=1, which="SA", v0=np.ones(mat.shape[0]), tol=1e-12)
    q = np.zeros(len(cost), np.int64)
    q[use] = np.rint(1e6 * abs(v[:, 0])).astype(np.int64)
    assert 0 < q.max() <= 10**6
    q2 = int(q @ q)
    electric = int(q @ (q * cost))
    exchange = int(q @ (lap @ q))
    # pi/28 < 11/98
    assert 1000 * (98 * electric + 108 * 11 * exchange) < 174 * 108 * 98 * q2
    return dict(
        bounds=out,
        count_four_counterprice=(electric / 108 + b.RATE / 7 * exchange) / q2,
    )


def read(a, v):
    # Electric squares and odd probabilities on each individual contact.
    w = v[:, :, 0]
    p = abs(w) ** 2
    size = a.hi - a.lo
    electric = np.zeros(size + 1)
    odd = np.zeros(size + 1)
    for k in range(4):
        if k < 3:
            f = p @ (b.F[k] ** 2)
            np.add.at(electric, a.x[k] - a.lo, f)
            np.add.at(electric, a.x[k + 1] - a.lo, -f)
            same = a.x[k] + 1 == a.x[k + 1]
            np.add.at(
                odd, a.x[k, same] - a.lo, abs(w[same, k] - w[same, k + 1]) ** 2 / 2
            )
        i, u = a.slots[k]
        np.add.at(odd, a.x[k, i] - a.lo, (abs(w[i] - w[u]) ** 2).sum(axis=1) / 2)
    return np.cumsum(electric)[:-1] / 108, 2 * b.RATE * odd[:-1]


def flight(layers, pad):
    lo, hi = b.cone(LO, HI, layers)
    a = b.Space(lo - pad, hi + pad)
    launch = b.Space(LO, HI)
    ground, _ = launch.ground(7, 1)
    v = np.zeros((a.size, 4, 1), complex)
    v[b.indices(launch.x - a.lo), :, 0] = ground * np.exp(
        1j * (launch.x - b.CENTER).sum(axis=0)[:, None] * b.KICKS[1]
    )
    links = np.arange(a.lo, a.hi)
    price = np.exp(-1j * a.cost / 108)
    inside = (a.x[0] >= LO) & (a.x[3] <= HI)
    rows = []
    for t, layer in enumerate(layers):
        active = np.isin(links, layer)
        next_active = np.isin(links, layers[(t + 1) % len(layers)])
        adjacent = np.isin(links - 1, layer) | np.isin(links + 1, layer)
        field, swap = read(a, v)
        _, passive = read(a, v * price[:, :, None])
        plan = b.layers_for(a, [layer])[0]
        start = v.copy()
        b.step(v, plan, price, 1)
        after, end = read(a, v)
        df = after - field
        ds = end - swap
        assert abs(df[~active]).max() < 1e-12
        assert np.max(abs((df + ds)[active]), initial=0) < 1e-12
        assert np.max(abs((end - passive)[~(active | adjacent)]), initial=0) < 1e-12
        # Keep just the neighbouring active pairs for each inactive sign.
        local = {}
        for k in np.flatnonzero(adjacent & ~active):
            mask = tuple(i for i in layer if abs(i - links[k]) == 1)
            if mask not in local:
                probe = start.copy()
                b.step(probe, b.layers_for(a, [mask])[0], price, 1)
                local[mask] = read(a, probe)[1]
            assert abs(local[mask][k] - end[k]) < 1e-12
        outside = (links < LO) | (links >= HI)
        gain = df + ds / 7
        switch = next_active * end - active * end
        delta = passive - swap
        residual = end - passive
        assert np.isclose(abs(v).ravel() @ abs(v).ravel(), 1, atol=1e-11, rtol=0)
        rows.append(
            dict(
                count=t + 1,
                leave=float((abs(v[~inside]) ** 2).sum()),
                price=float(after.sum() + end.sum() / 7),
                gain=float(gain.sum()),
                active=float(6 * df.sum() / 7),
                idle_phase=float(delta[~active].sum() / 7),
                neighbour=float(residual[~active].sum() / 7),
                outside=float(gain[outside].sum()),
                switch=float(switch.sum()),
                current=float(after.sum() + end[active].sum()),
                next=float(after.sum() + end[next_active].sum()),
                links={
                    str(i): [float(q) for q in (df[k], ds[k], delta[k], switch[k])]
                    for k, i in enumerate(links)
                    if lo - 1 <= i <= hi
                },
            )
        )
    return rows


def run():
    raw = Path(__file__).with_name("split.json").read_bytes()
    r = json.loads(raw)
    data, _, layers, _ = b.setup()
    assert (
        data["manifest_sha256"] == r["manifest_sha256"]
        and b.GUIDE_SHA == r["guide_sha256"]
    )
    cert = certificate(layers)
    rows = flight(layers, 1)
    b.check(rows, flight(layers, 3))
    for t, row in enumerate(rows):
        assert abs(row["price"] - r["symmetric"][t + 1]["price"]) < 1e-11
    return dict(
        manifest_sha256=r["manifest_sha256"],
        guide_sha256=b.GUIDE_SHA,
        split_sha256=sha256(raw).hexdigest(),
        certificate=cert,
        initial=r["symmetric"][0]["price"],
        columns=[
            "field_change",
            "exchange_change",
            "electric_only_exchange_change",
            "switch",
        ],
        rows=rows,
    )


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
