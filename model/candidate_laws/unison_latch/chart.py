"""Check every active commitment, including writes without a hand sign."""

from math import comb
import json
import numpy as np
from ..unison_reply import packet
from . import acquire as A

QUADS = ((0, 8, 11, 19), (0, 9, 10, 17), (1, 7, 10, 18))


def parents(info):
    # Each next active root binds its own and the three adjacent roots.
    # recover the static set and confirm it on each local appointment list
    links = np.asarray(info["neighbors"])
    adj = np.zeros((20, 20), int)
    adj[np.arange(20)[:, None], links] = 1
    if (
        not np.array_equal(adj, adj.T)
        or np.trace(adj) != 0
        or np.any(adj.sum(axis=1) != 3)
    ):
        raise ValueError("invalid imports")
    return adj


def lags(adj):
    reach = np.eye(20, dtype=bool)
    out = np.full((20, 20), -1)
    for gap in range(6):
        out[(out < 0) & reach] = gap
        reach |= (reach @ adj) > 0
    if (out < 0).any() or not np.all((out == 5).sum(axis=1) == 1):
        raise ValueError("need a unique antipode")
    return out


def tetrahedra(d):
    # Remove any latest first-layer event. Every other early event
    # precedes every late one in chart time, via the omitted event
    # in the one case of incomparable antipodes.
    table = {}
    for omit in range(20):
        for quad in QUADS:
            masks = (d[:, quad] <= 2) @ np.array([1, 2, 4, 8])
            if set(range(1, 15)) <= set(np.delete(masks, omit)):
                table[str(omit)] = list(quad)
                break
        else:
            raise ValueError("missing subset on one side")
    return table


def frame(adj):
    eig, v = np.linalg.eigh(adj)
    np.testing.assert_allclose(eig[-4:-1], np.sqrt(5), atol=1e-11, rtol=0)
    n = v[:, -4:-1]
    return n / np.linalg.norm(n, axis=1)[:, None]


def flat(n, delta=0.75):
    eta = np.repeat(np.arange(-2, 3) * delta, 20)
    t = np.tan(eta)
    x = np.tile(n, (5, 1)) / np.cos(eta)[:, None]
    dt = t[None, :] - t[:, None]
    ds2 = dt**2 - np.sum((x[:, None] - x[None, :]) ** 2, axis=-1)
    proper = np.sqrt(ds2[np.arange(0, 80, 20), np.arange(20, 100, 20)])
    return (
        (dt > 0) & (ds2 >= 0),
        float(abs(ds2[~np.eye(100, dtype=bool)]).min()),
        proper,
    )


def dependency(adj, length):
    # Direct propagation of sets of record identities, without fitting distances.
    count = length * 20
    r = np.zeros((count, count), bool)
    for k in range(1, length):
        p = 20 * k
        active = r[:, p - 20 : p].copy()
        active[p - 20 : p] = np.eye(20, dtype=bool)
        r[:, p : p + 20] = active | ((active @ adj) > 0)
    return r


def full(n, length, trend):
    # A supplied comoving period per write. Each conformal gap is the
    # integral of its reciprocal scale over that period.
    w = np.repeat(np.arange(length), 20)
    eta = 0.76 * w - 0.02 * trend * (w * w / max(1, length - 1) - w)
    angle = np.arccos(np.clip(n @ n.T, -1, 1))
    delta = eta[None, :] - eta[:, None]
    return (delta > 0) & (delta >= np.tile(angle, (length, length)))


def report():
    data = []
    ref = None
    for arm, _, (info, t, h) in A.load("fit"):
        if arm[-1] is not None:
            continue
        adj = parents(info)
        np.testing.assert_array_equal(
            np.sort(t["lab"], axis=-1),
            np.tile(np.sort(info["neighbors"]), (len(h), 1, 1)),
        )
        if ref is None:
            ref = adj
        np.testing.assert_array_equal(adj, ref)
        n = frame(adj)
        d = lags(adj)
        np.testing.assert_allclose(
            n @ n.T,
            np.array([1, np.sqrt(5) / 3, 1 / 3, -1 / 3, -np.sqrt(5) / 3, -1])[d],
            atol=1e-10,
            rtol=0,
        )
        table = tetrahedra(d)
        chart, margin, proper = flat(n)
        order = dependency(adj, len(h))
        for trend in (-1, 0, 1):
            np.testing.assert_array_equal(full(n, len(h), trend), order)
        windows = max(0, len(h) - 4)
        for k in range(windows):
            block = slice(20 * k, 20 * k + 100)
            np.testing.assert_array_equal(chart, order[block, block])
        data.append(
            dict(
                seed=arm[3],
                writes=len(h),
                windows=windows,
                signs=int(np.count_nonzero(h)),
                pairs=comb(len(h) * 20, 2),
                comparable=int(order.sum()),
            )
        )
    return dict(
        receipt=packet.digest(A.paths("fit")[0]),
        writers=packet.digest(A.HERE / "../unison/versions.py"),
        proof=packet.digest(A.HERE / "../unison_loom/Diamond.lean"),
        histories=data,
        quads=table,
        panel=dict(
            pairs=4950,
            comparable=int(chart.sum()),
            margin=margin,
            straight_durations=proper.tolist(),
        ),
    )


if __name__ == "__main__":
    (A.HERE / "chart.json").write_text(
        json.dumps(report(), indent=2, allow_nan=False) + "\n"
    )
