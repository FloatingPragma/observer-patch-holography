"""A common duration comparison on the ten-holder guide with one parked charge."""

from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags, eye, kron

from ..row_13 import mobile_nine as mobile

s = mobile.s


def layouts():
    items = []
    for ups in combinations(range(10), 3):
        for lower in sorted(set(range(10)) - set(ups)):
            items.append([4 if i in ups else 5 if i == lower else 1 for i in range(10)])
    w = np.array(sorted(items), dtype=int)
    stride = 6 ** np.arange(9, -1, -1, dtype=np.int64)
    cuts = np.cumsum(np.array(mobile.m.Q)[w], axis=1) - 3
    assert not cuts[:, -1].any()
    return w, stride, w @ stride, cuts


class Positive(s.Guide):
    """Collapse the symmetric neutral slots for diagonalization only."""

    def __init__(self, data=None):
        self.data = layouts() if data is None else data
        w, stride, codes, cuts = self.data
        self.d = cuts[:, :-1] ** 2 / 108
        self.y = np.repeat(self.d.sum(1), 5)
        self.eye = eye(len(self.y), format="csr")
        self.signs, self.det = s.p.e.projection()
        self.gates = []
        for k in range(9):
            y = w.copy()
            y[:, [k, k + 1]] = w[:, [k + 1, k]]
            ix = codes.searchsorted(y @ stride)
            swap = kron(eye(len(w), format="csr")[ix], eye(5), format="csr")
            both = (w[:, k] == 1) & (w[:, k + 1] == 1)
            ranks = (w[:, :k] == 1).sum(1)
            for j, sign in enumerate(self.signs):
                swap += kron(
                    diags((both & (ranks == j)).astype(float)),
                    sign - np.eye(5),
                    format="csr",
                )
            swap.data[abs(swap.data) < 1e-13] = 0
            swap.eliminate_zeros()
            self.gates.append((swap, ix))


@lru_cache(maxsize=1)
def basis():
    g = Positive()
    # Symmetric time origin on the alternating calendar. Verify on original layers.
    d = s.drift(0.5 * g.y)
    r = g.layer(range(0, 9, 2), 0.5) @ d
    mid = d @ g.layer(range(1, 9, 2)) @ d
    u = (r @ mid @ r.T).toarray()
    assert np.max(abs(u - u.T)) < 1e-12
    j = u.real + 0.271 * u.imag
    del u
    _, vectors = eigh(j, driver="evd", overwrite_a=True)
    steps = [g.layer(row) for row in s.LAYERS]
    h = [g.generator(row) for row in s.LAYERS]
    price = []
    phase = []
    error = []
    keep = []
    for i in range(0, len(vectors), 96):
        start = g.undo(r.conj().T @ vectors[:, i : i + 96])
        x = start
        cost = np.zeros(x.shape[1])
        for turn, generator in zip(steps, h, strict=True):
            cost += np.einsum("ij,ij->j", x.conj(), generator @ x).real
            x = turn @ x
        z = np.einsum("ij,ij->j", start.conj(), x)
        z /= abs(z)
        price.extend(cost)
        phase.extend(z)
        error.extend(np.linalg.norm(x - start * z, axis=0))
        for k in np.argsort(cost)[:3]:
            line = start[:, k]
            keep.append(
                (
                    cost[k],
                    i + k,
                    line * np.exp(-1j * np.angle(line[np.argmax(abs(line))])),
                )
            )
    z = np.array(phase)
    p = np.array(price)
    order = np.argsort(np.angle(z))
    delta = abs(z[order] - np.roll(z[order], 1))
    gap = np.empty_like(delta)
    gap[order] = np.minimum(delta, np.roll(delta, -1))
    ratio = (np.array(error) + 1.1e-10) / gap
    return p, z, np.array(error), gap, ratio, sorted(keep)[:3]


def lift(columns):
    w, stride, _, _ = layouts()
    marked = np.repeat(w, 3, axis=0)
    marked[np.arange(len(marked)), np.where(w == 4)[1]] = 0
    order = np.argsort(marked @ stride)
    marked = marked[order]
    codes = marked @ stride
    assert min(np.diff(codes)) > 0
    cuts = np.cumsum(np.array(mobile.m.Q)[marked], axis=1) - 3
    y = np.repeat(columns.reshape(len(w), 5, -1), 3, axis=0)[order] / np.sqrt(3)
    return (marked, stride, codes, cuts), y


def response(columns, phases):
    """Read positions and pair signs on the actual 2,520 layouts including the vacancy."""
    data, start = lift(columns)
    signs = s.p.e.projection()[0]
    tags = mobile.receiver(data, signs)
    turns = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in signs]
    gates = [mobile.m.gate(k, data, turns) for k in range(9)]
    cost = (data[-1] ** 2).sum(1) / 108
    drift = np.exp(-1j * cost)[:, None, None]

    def step(t, row):
        t *= drift
        for k in row:
            gates[k](t)

    x = start.copy()
    reports = []
    for row in s.LAYERS:
        reports.append(tags(x @ s.probes()))
        if 4 in row:
            paired = mobile.crossings(data, x, signs, step, minority=5)
        step(x, row)
    assert np.linalg.norm(x - start * phases) < 1e-10
    return reports, paired


def split_cost(data, margin=3.5):
    """Every coherent layout of two rank-ordered determinants, exchanges left on."""
    g = Positive(data)
    assert len(g.data[0]) == 2520
    gens = [g.generator(row) for row in s.LAYERS]
    gates = [g.layer(row) for row in s.LAYERS]
    for start in range(4):
        p = kron(eye(len(g.data[0])), g.det[:, None], format="csr")
        price = 0
        for visit in range(4):
            j = (visit + start) % 4
            price += p.conj().T @ (gens[j] @ p)
            if visit < 3:
                p = gates[j] @ p
        # Positive semidefinite factor plus a small norm error suffices.
        gap = (price - margin * eye(price.shape[0])).toarray()
        root = np.linalg.cholesky(gap)
        assert np.linalg.norm(gap - root @ root.conj().T) < 1e-8


def nanounits(value):
    return np.rint(np.asarray(value) * s.UNIT).astype(int).tolist()


def visits(data, launch):
    """Split the measured D into electric squares and active odd frequencies."""
    g = Positive(data)
    x = launch.reshape(len(g.y), 2)
    assert np.linalg.norm(x.conj().T @ x - np.eye(2)) < 1e-10
    w = data[0]
    centre = np.where(w != 0)[1].reshape(-1, 9)[:, 4]
    distance = abs(np.arange(10) - centre[:, None])
    charge = np.array(mobile.m.Q)[w] / 3
    shells = np.stack([(charge * (distance == r)).sum(1) for r in range(6)])
    observations = []
    for _ in range(2):
        for links in s.LAYERS:
            a = x @ s.probes()
            p = (abs(a.reshape(-1, 5, 4)) ** 2).sum(1)
            electric = (data[-1][:, :9] ** 2).T @ p
            odd = np.array(
                [(abs(a - g.gates[k][0] @ a) ** 2).sum(0) / 4 for k in links]
            )
            observations.append(
                dict(
                    square=nanounits(electric),
                    odd=nanounits(odd),
                    shells=nanounits(shells @ p),
                )
            )
            x = g.layer(links) @ x
    return observations


def read(mounted=False):
    chart = s.wiring(mounted)
    path = mobile.m.route(12, mounted)
    assert path["holders"][2:] == chart["holders"] and path["holders"][1] == 1557806145
    p, z, err, gap, ratio, keep = basis()
    indices = [int(k) for _, k, _ in keep[:2]]
    assert indices == np.argsort(p)[:2].tolist()
    assert max(err) < 1e-6
    assert len(p) == 4200 and np.min(gap) > 3e-5 and max(ratio) < 0.001
    assert max(ratio[indices]) < 3e-7
    assert min(np.delete(p - 80 * ratio - 1e-8, indices)) > 3.218
    columns = np.column_stack([v for _, _, v in keep[:2]])
    panels, paired = response(columns, z[indices])
    pn, yn, _ = mobile.lift()
    pp, yp = lift(columns)
    for data in (pn, pp):
        split_cost(data)
    return dict(
        **chart,
        companion=path["holders"][1],
        parked_priority=path["priorities"][1],
        dimensions=dict(
            symmetric_P=len(p), each_active=5 * len(pn[0]), each_split=len(pp[0])
        ),
        unit=s.UNIT,
        external_P=nanounits(1 / 3),
        indices=indices,
        prices=nanounits(np.sort(p)[:5]),
        angles=nanounits(-np.angle(z[indices])),
        panels=panels,
        paired=paired,
        split_factor=3.5,
        N=visits(pn, yn),
        P=visits(pp, yp),
    )


verify = s.replay("prices", "angles", "panels", "paired", "N", "P")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
