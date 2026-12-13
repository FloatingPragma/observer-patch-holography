"""One count certifies passive neutral labels for charged motion on five cells."""

from itertools import combinations
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...research.free_records.box import cli
from . import waves


def rotations(count):
    """Nine neutral ranks after removing the lower, for each occupied cell."""
    labels = list(combinations(range(9), count))
    index = {t: j for j, t in enumerate(labels)}
    flips = []
    for a in range(8):
        p = {a: a + 1, a + 1: a}
        flips.append([index[tuple(sorted(p.get(x, x) for x in t))] for t in labels])
    ops = []
    for j in range(5):
        v = np.eye(len(labels))
        for k in range(5):
            if k != j:
                b = 2 * k - int(k > j)
                v = ((1 - 1j) * v + (1 + 1j) * v[flips[b]]) / 2
        ops.append(v)
    return ops


def losses(count):
    ops = rotations(count)
    a = sum(ops) / 5
    w = np.linalg.eigvalsh(np.eye(len(a)) - a.conj().T @ a)
    pair = (ops[0] + ops[-1]) / 2
    e = np.linalg.eigvalsh(np.eye(len(a)) - pair.conj().T @ pair)
    return dict(
        uppers=count,
        orders=len(a),
        least_nonzero_loss=float(w[1]),
        greatest_loss=float(w[-1]),
        endpoint_nullity=int(sum(e < 1e-10)),
    )


def sectors(links, f):
    ref, ix, _ = waves.short.alternating(links, f, waves.PATH)
    init = dict(zip(ref.owners, ref.initial, strict=True))
    init[waves.PATH[0]] = 4
    s = Sector(ref.edges, init, ref.fluxes[0])
    assert (s.layers, s.exterior) == (ref.layers, ref.exterior)
    order = np.full((10, 9), -1)
    for n, word in enumerate(s.words):
        x, y = [waves.PATH.index(s.owners[word.index(label)]) for label in (5, 4)]
        assert s.fluxes[n] == ref.fluxes[ix[x]]
        order[x, y - int(y > x)] = n
    assert sorted(order.flat) == list(range(90))
    return s, order, ref, ix


def layers(s, order):
    flat = order.ravel()
    return [expm(-1j * s._generator(active)[np.ix_(flat, flat)]) for active in s.layers]


def observe(visits, k, rank):
    """Charged comparison with neutral ranks aligned and left unread at the stop."""
    cells = np.exp(1j * (pi + k) * np.arange(-2, 3)) / sqrt(5)
    start = np.stack(
        [np.kron(np.kron(cells, r), rank) for r in waves.short.PROBES], axis=1
    )
    a, b = visits
    mid = a @ start
    same = np.einsum("j,jir->ir", cells.conj(), mid[:, 0].reshape(5, 2, 9))
    first = float(np.linalg.norm(same) ** 2)
    after = b @ mid
    raw, kept = [], []
    for stop in (after, b @ (a @ after)):
        y = stop.reshape(5, 2, 9, 3)
        out = np.stack(
            [r.conj() @ y[2, :, :, i] for i, r in enumerate(waves.short.PROBES)]
        )
        raw.append(np.sum(abs(out) ** 2, axis=1).tolist())
        kept.append((abs(out.sum(axis=1) / 3) ** 2).tolist())
    u, v = after.reshape(5, 2, 9, 3)[2:4, :, :, 0]
    fringes = [float(np.linalg.norm(vec) ** 2 / 2) for vec in (u - v, u + 1j * v)]
    return dict(
        first_match=first,
        returns=raw,
        fringes=fringes,
        uniform_pass=float(abs(sum(rank) / 3) ** 2),
        joint_returns=kept,
    )


def guide(links, f):
    s, order, _, _ = sectors(links, f)
    visits = layers(s, order)
    data = []
    for k in (0.0, 0.1):
        for name, c in (
            ("even", np.ones(9)),
            ("alternating", (-1.0) ** np.arange(9)),
            ("single_sign", np.array([1] * 4 + [-1] + [1] * 4)),
        ):
            record = observe(visits, k, c / 3)
            data.append(dict(k=k, neutral=name, **record))
    return dict(f=f, trials=data)


def read(mounted=False):
    links = waves.wiring(mounted)
    return dict(
        release=waves.step.s.RELEASE,
        manifest_sha256=waves.step.PIN,
        archive_sha256=waves.step.DIGEST,
        level=4,
        seed=waves.step.s.SEED,
        holders=list(waves.PATH),
        counts_per_sweep=2,
        rank_tests=[losses(i) for i in range(1, 5)],
        comparisons=[guide(links, f) for f in (-1, 0)],
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
