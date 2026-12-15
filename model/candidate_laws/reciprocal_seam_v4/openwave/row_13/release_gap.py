"""Released pair, matched references, and a common lower limit with coherence."""

from pathlib import Path
from functools import lru_cache
import json
from itertools import combinations
import numpy as np
from scipy.sparse import bmat, csr_matrix, diags
from scipy.sparse.linalg import cg
from . import neutral_reach as n, coherent_floor as c

s = c.s
e = c.e
OUT = Path(__file__).with_suffix(".json")
DEPTH = 19
BONUS = 5000
REBATE = [202] * 10 + [150, 60, 30, 10] + [0] * (DEPTH - 14)


def anchor(m):
    positions = list(combinations(range(1, m + 1), 3))
    ids = {x: i for i, x in enumerate(positions)}
    field = np.array(positions) @ [5, 3, 1]
    out = np.array([int(x[-1] == m) for x in positions])
    edges = []
    for i, x in enumerate(positions):
        for j in range(3):
            for step in [-1, 1]:
                y = (*x[:j], x[j] + step, *x[j + 1 :])
                if y in ids:
                    edges.append((i, ids[y]))
    diag = field * e.F + 6 * e.G - out * (2 * e.G // 3)
    penalty = REBATE[m - 3] if m - 3 < len(REBATE) else 0
    return e.certify(diag, edges, 405522 - penalty, 5000)[0]


@lru_cache(maxsize=1)
def wall():
    # Floating proposal only. A positive integer witness settles the claim.
    x, f, adj, diag, _ = s.shapes()
    num = len(x)
    g = e.G
    bulk = 16 * s.exact_data()[0]
    idx = np.arange(num)
    i = idx[x[:, 3] < 24]
    j = i + 4
    J = csr_matrix((np.ones(len(i), int), (i, j)), shape=adj.shape)
    inner = adj - J - J.T
    assert np.all(inner.data > 0)
    d = f * e.F + g * diag - 108 * 188294
    end = d - 108 * BONUS
    end[i] -= g
    end[idx % 4 != 3] += g // 3
    layers = [[None] * DEPTH for _ in range(DEPTH)]
    for k, rebate in enumerate(REBATE):
        t = (end if k == 0 else d) - 108 * rebate
        layers[k][k] = diags(t, 0, dtype=np.int64) - g * inner
        if k:
            layers[k][k - 1] = -g * J
            layers[k - 1][k] = -g * J.T
    a = bmat(layers, format="csr")
    b = np.zeros((DEPTH, num), dtype=np.int64)
    b[-1, j] = g * bulk[i]
    b = b.ravel()
    q = a.diagonal()
    start = b + 100 * q * np.tile((bulk / 1e9) ** 0.8, DEPTH)
    sol, rc = cg(a, start, rtol=2e-12, maxiter=3000, M=diags(1 / q))
    assert rc == 0 and np.all(np.abs(sol) < 5 * 10**10)
    v = np.maximum(1, np.rint(sol).astype(np.int64))
    assert a.dtype == np.int64 and q.min() > 0
    assert np.all((a - diags(q, 0, dtype=np.int64)).data <= 0)
    # Sum of all off-diagonal contributions, including the last fixed layer.
    assert np.all(q - a @ np.ones(len(q), int) <= 8 * g) and b.max() < g * 5 * 10**10
    for _ in range(100):
        assert np.all(v > 0) and v.max() < 5 * 10**10 and np.all(v <= 4 * 10**18 // q)
        diff = a @ v - b
        if diff.min() >= 0:
            v = v.reshape(DEPTH, num)
            assert np.all(v[-1, j] <= bulk[j])
            return v
        v += np.maximum(0, (-diff + q - 1) // q)
    raise ArithmeticError("no verified wall vector")


def release(side, slot):
    m = n.pair.t
    source = n.pair.N_PHASE if side == "N" else n.pair.P_PHASE
    data, x = n.pair.lines(side, json.loads(source.read_bytes()))
    guide, _ = m.f.panel(side)
    assert np.array_equal(data[0], guide.data[0])
    tr = [(np.eye(5) + z - 1j * (np.eye(5) - z)) / 2 for z in guide.signs]
    state, src = m.extension(guide, side)
    w, stride, codes, cuts = state
    v = np.zeros((len(w), 5, 2), complex)
    v[src] = x
    price = (cuts**2).sum(1) / 108
    wait = np.exp(-1j * price)
    gates = [m.m.gate(k, state, tr) for k in range(11)]
    records = []
    for stop in range(8):
        assert not v[w[:, 0] != 0].any()
        np.testing.assert_allclose(m.gram(v), np.eye(2), atol=1e-10, rtol=0)
        if stop in (0, 7):
            bill = v.reshape(-1, 2).conj().T @ (price[:, None, None] * v).reshape(-1, 2)
            odd = []
            for k in range(11):
                addr = codes.searchsorted(
                    codes + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
                )
                sw = v[addr]
                pair = (w[:, k] == 1) & (w[:, k + 1] == 1)
                rank = (w[:, :k] == 1).sum(1)
                for r, sign in enumerate(guide.signs):
                    hit = pair & (rank == r)
                    sw[hit] = sign @ v[hit]
                odd.append(m.facts(m.gram((v - sw) / 2)))
            records.append(
                dict(
                    electric=m.facts(bill),
                    odd=odd,
                    triples=m.facts(m.gram(guide.det @ v)),
                    guard=m.facts(m.gram(v[cuts[:, -2] != 0])),
                )
            )
        if stop < 7:
            v *= wait[:, None, None]
            for k in np.flatnonzero(slot[-11:] == stop + 1):
                gates[k](v)
    return records


def report():
    _, slots = n.chart()
    wall()
    return dict(
        manifest=s.report()["manifest"],
        wall_depth=DEPTH,
        rebates=REBATE,
        anchor_checks=[int(anchor(m).sum()) for m in range(3, 34)],
        survey_units=n.UNIT,
        stops=[0, 7],
        records={side: release(side, slots) for side in "NP"},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
