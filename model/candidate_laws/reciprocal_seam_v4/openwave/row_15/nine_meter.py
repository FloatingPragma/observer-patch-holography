"""Compare two nine-holder charge sectors with the same tenth holder present."""

from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags

from ..row_13 import steady_floor as floor
from ..row_13.collective import detector

s = floor.s
LAYERS = tuple(tuple(k for k in layer if k != 8) for layer in s.LAYERS)
STOPS = (0, 1, 8, 32, 64)


def record(a):
    return np.rint(s.UNIT * np.asarray(a)).astype(int).tolist()


def determinants(g):
    """One column per unordered 3+3 partition of six positive ranks."""
    tensors = []
    for two in combinations(range(1, 6), 2):
        order = [0, *two, *(i for i in range(1, 6) if i not in two)]
        v = g.det
        for j in range(6):
            i = order.index(j)
            while i > j:
                order[i - 1], order[i] = order[i], order[i - 1]
                v = g.signs[i - 1] @ v
                i -= 1
        tensors.append(v)
    return np.column_stack(tensors)


def guide(symmetric, field=0):
    g = s.Guide()
    w = g.data[0]
    if field:
        cuts = g.data[-1].copy()
        cuts[:, :-1] += field
        g.data = (*g.data[:-1], cuts)
        g.d = cuts[:, :-1] ** 2 / 108
        g.y = np.repeat(g.d.sum(1), 5)
    if symmetric:
        # A fully symmetric colour tensor, still two of each colour.
        for k, (swap, ix) in enumerate(g.gates):
            cc = np.repeat((w[:, k] == 1) & (w[:, k + 1] == 1), 5).astype(float)
            g.gates[k] = (diags(cc) + diags(1 - cc) @ swap, ix)
    return g


@lru_cache(maxsize=8)
def bank(companion, symmetric=False, field=0):
    g = guide(symmetric, field)
    ids = np.repeat(g.data[0][:, 9] == companion, 5)
    if symmetric:
        ids &= np.arange(len(ids)) % 5 == 0
    gates = [g.layer(layer)[ids][:, ids] for layer in LAYERS]
    h = [g.generator(layer)[ids][:, ids] for layer in LAYERS]
    u = gates[3] @ gates[2] @ gates[1] @ gates[0]
    a = u * (0.5 - 0.1355j)
    _, v = eigh((a + a.conj().T).toarray(), driver="evd")
    end = u @ v
    z = np.einsum("ij,ij->j", v.conj(), end)
    z /= abs(z)
    err = np.linalg.norm(end - v * z, axis=0) + 1.1e-10
    order = np.argsort(np.angle(z))
    delta = abs(z[order] - np.roll(z[order], 1))
    gap = np.empty_like(delta)
    gap[order] = np.minimum(delta, np.roll(delta, -1))
    ratio = err / gap
    assert max(ratio) < 0.005
    prices = np.zeros(len(z))
    x = v
    for gate, gen in zip(gates, h, strict=True):
        prices += np.einsum("ij,ij->j", x.conj(), gen @ x).real
        x = gate @ x
    i, j = np.argsort(prices)[:2]
    assert abs(prices[i] - prices[j]) > 0.1
    assert ratio[i] < 2e-7
    assert min(np.delete(prices - 70 * ratio - 1e-8, i)) > prices[j] - 0.001
    first = np.zeros(len(ids), complex)
    first[ids] = v[:, i]
    return first, z[i], prices[[i, j]]


def panels(companion):
    g = s.Guide()
    w = g.data[0]
    even = np.eye(5)
    for j in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[j]) / 2
    det = determinants(g)
    match = detector(g.signs)
    charge = np.array(s.p.e.m.Q)[w] / 3
    base, z, p = bank(companion)
    _, r, ref = bank(companion, True)
    v = base
    stops = []
    for links, joined, old in zip(LAYERS, s.LAYERS, floor.four(), strict=True):
        t = v.reshape(-1, 5)
        choices = abs(t @ det) ** 2
        after = g.layer(joined) @ v
        rows = (abs(t) ** 2).sum(1)
        stops.append(
            dict(
                profile=record(rows @ charge),
                square=record(rows @ (g.data[-1][:, :9] ** 2)),
                odd=record(
                    [np.linalg.norm(v - g.gates[k][0] @ v) ** 2 / 4 for k in links]
                ),
                even=record(np.linalg.norm(t @ even) ** 2),
                round_robin=record(np.vdot(t, t @ match).real),
                split=record(choices.sum(0)),
                best_layout=record(choices.max(1).sum()),
                old_lines=record(abs(v.conj() @ old) ** 2),
                changed_charge=record(
                    np.linalg.norm(after.reshape(-1, 5)[w[:, 9] != companion]) ** 2
                ),
            )
        )
        v = g.layer(links) @ v
    assert np.linalg.norm(v - z * base) < 1e-10
    return dict(
        duration=record(p),
        phase=record(-np.angle(z)),
        symmetric_duration=record(ref),
        symmetric_phase=record(-np.angle(r)),
        stops=stops,
    )


def endpoint(field=0, original=False):
    """Restore 8 once at the end. Count every L at the last holder."""
    g = guide(False, field)
    (left, zn, pn), (right, zp, pp) = [
        bank(c, False, 0 if original else field) for c in (4, 5)
    ]
    tr = [(np.eye(5) + t - 1j * (np.eye(5) - t)) / 2 for t in g.signs]
    gates = [s.p.e.m.gate(k, g.data, tr) for k in range(9)]
    drift = np.exp(-1j * (g.data[-1] ** 2).sum(1) / 108)
    mask = g.data[0][:, 9] == 5

    def visit(x, links):
        x *= drift[:, None, None]
        for k in links:
            gates[k](x)

    def last(x):
        y = x.copy()
        for links in s.LAYERS[:3]:
            visit(y, links)
        return y[mask].reshape(-1, x.shape[-1])

    pair = np.column_stack((left, right)).reshape(-1, 5, 2)
    # Fix the arbitrary relative source phase by maximizing this port at zero delay.
    a, b = last(pair).T
    m = np.vdot(a, b)
    assert abs(m) > 1e-6
    launch = np.array([[1, 1, 1, 1], [1, -1, 1j, -1j]]) / np.sqrt(2)
    launch[1] *= np.conj(m) / abs(m)
    x = pair @ launch
    data = []
    for n in range(STOPS[-1] + 1):
        if n in STOPS:
            y = last(x)
            assert np.allclose(
                np.linalg.norm(x.reshape(-1, 4), axis=0), 1, rtol=0, atol=1e-10
            )
            data.append(record((abs(y) ** 2).sum(0)))
        if n < STOPS[-1]:
            for links in LAYERS:
                visit(x, links)
    out = dict(background=field, terminal_L=data)
    if not original:
        out.update(duration=record([pn[0], pp[0]]), phase=record(-np.angle([zn, zp])))
    return out


def read(mounted=False):
    raw = Path(floor.__file__).with_suffix(".json").read_bytes()
    chart = s.wiring(mounted)
    assert all(json.loads(raw)[k] == v for k, v in chart.items())
    return dict(
        **chart,
        floor_sha256=sha256(raw).hexdigest(),
        unit=s.UNIT,
        active=[list(layer) for layer in LAYERS],
        N=panels(4),
        P=panels(5),
        sweeps=list(STOPS),
        ports=endpoint(),
        shifted=endpoint(-1),
        switched=endpoint(-1, True),
    )


verify = s.replay("N", "P", "ports", "shifted", "switched")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
