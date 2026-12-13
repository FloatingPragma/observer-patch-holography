"""Can a conserved joined observable price two triples plus local switching work?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ..row_13 import fragment_meter as f
from ..row_13.joint_rates import replay

UNIT = 10**8
LINKS = ((4, 5), (4, 3), (1, 0), (1, 2), (2, 3))


def setup():
    # Triples in B,A,H | H,A,B order. Both arrows start at the centre A
    # of each triple except the fifth, from the left H to the right H.
    s = Sector(LINKS, dict(enumerate((0, 5, 4, 4, 5, 0))), (0, -3, 0, -3, 0))
    a = Sector(((0, 2), (0, 1)), {0: 5, 1: 4, 2: 0}, (0, -3))
    ix = np.array(
        [
            s.words.index((left[2], left[0], left[1], right[1], right[0], right[2]))
            for left in a.words
            for right in a.words
        ]
    )
    v = np.eye(90)[:, ix]
    assert s.layers == ((0, 2), (1, 3), (4,))
    assert s.exterior == (0, 0, -3, -3, 0, 0)
    assert all(s.fluxes[i][-1] == 0 for i in ix)
    return s, a, v, np.array(s.words)[ix]


def modes(u):
    z, cols = np.linalg.eig(u)
    assert np.max(np.linalg.norm(u @ cols - cols * z, axis=0)) < 1e-12
    assert np.min(abs(z[:, None] - z) + np.eye(len(z))) > 0.00038
    phases = (-np.angle(z)) % (2 * np.pi)
    order = np.argsort(phases)
    return phases[order], cols[:, order]


def controls(s, a, v):
    # Unchanged clock on the isolated reference, including the third wait.
    h = [a._generator(j) for j in (*a.layers, ())]
    assert sum(np.linalg.norm(x, 2) for x in h) < 3.65
    r = [expm(-1j * x) for x in h]
    half = r[2] @ r[1] @ r[0]
    phases, cols = modes(half)
    assert 0.2 < phases.min() and phases.max() < 3.5
    price = (cols * phases) @ cols.conj().T
    total = np.kron(price, np.eye(6)) + np.kron(np.eye(6), price)
    steps = [expm(-1j * s._generator(j)) for j in s.layers]
    wait = expm(-1j * s._generator(()))
    mid = steps[1] @ steps[0]
    np.testing.assert_allclose(
        wait @ mid @ v, v @ np.kron(half, half), atol=1e-13, rtol=0
    )
    return total, phases, steps, wait, cols


def vector(x):
    return np.concatenate([x.real.ravel(), x.imag.ravel()])


def basis(rows, words, omit):
    """All Hermitian four-inner effects, even conditional on the outer labels."""
    tail = words[:, [0, 5]]
    for i, j in np.argwhere((tail[:, None] == tail[None, :]).all(axis=2)):
        if i < j or (i == j and i in omit):
            continue
        x = np.outer(rows[i].conj(), rows[j])
        if i == j:
            yield vector(x)
        else:
            yield vector(x + x.conj().T)
            yield vector(1j * (x - x.conj().T))


def span(s, v, words, steps):
    u = steps[2] @ steps[1] @ steps[0]
    _, m = modes(u)
    # Omit one line since the first set of block effects spans I.
    columns = [vector(np.outer(x, x.conj())) for x in (v.T @ m).T[:-1]]
    columns.extend(basis(np.eye(36), words, ()))
    # Each pair of inner H labels is unchanged by the first matching.
    omit = np.unique(words[:, [2, 3]], axis=0, return_index=True)[1]
    columns.extend(basis(v.T @ steps[0] @ v, words, omit))
    x = v
    for t in range(4):
        if t != 1:
            columns.extend(vector(x.conj().T @ x[s.swaps[edge]]) for edge in (0, 2))
        if t < 3:
            x = steps[t] @ x
    return np.column_stack(columns), m


def all_prices(matrix, cols, words):
    """Quotient out the two constants and the common neutral exchange sign."""
    parity = np.repeat([1.0, -1.0] * 3, 2)
    neutral = np.eye(6)[
        [
            list(map(tuple, words)).index(tuple({0: 4, 4: 0, 5: 5}[x] for x in w))
            for w in words
        ]
    ]
    np.testing.assert_allclose(neutral @ cols, cols * parity[::2], atol=1e-11, rtol=0)
    terms = []
    for x in cols.T:
        proj = np.outer(x, x.conj())
        terms.extend(
            [vector(np.kron(proj, np.eye(6))), vector(np.kron(np.eye(6), proj))]
        )
    free = np.stack([np.tile([1, 0], 6), np.tile([0, 1], 6), parity], axis=1)
    basis = np.linalg.qr(free, mode="complete")[0][:, 3:]
    np.testing.assert_allclose(free.T @ basis, 0.0, atol=1e-13, rtol=0)
    extra = np.column_stack(terms) @ basis
    augmented = np.column_stack([matrix, extra])
    gram = augmented.T @ augmented - 2.0e-7 * np.eye(383)
    gram[-9:, -9:] -= 0.006**2 * np.eye(9)
    lower = np.linalg.cholesky(gram)
    assert np.linalg.norm(gram - lower @ lower.T, np.inf) < 1e-10


def witness(matrix, price):
    # 89 stationary projectors + 144 + 135 local effects + 6 outer signs.
    assert matrix.shape == (2592, 374)
    gram = matrix.T @ matrix - 0.003**2 * np.eye(374)
    lower = np.linalg.cholesky(gram)
    assert np.linalg.norm(gram - lower @ lower.T, np.inf) < 1e-10
    rhs = vector(price)
    r = rhs - matrix @ np.linalg.lstsq(matrix, rhs, rcond=None)[0]
    t = (r[:1296] + 1j * r[1296:]).reshape(36, 36)
    t = (t + t.conj().T) / 2
    assert np.linalg.norm(matrix.T @ vector(t)) < 1e-10
    assert np.linalg.norm(t) < 0.194
    vals, basis = np.linalg.eigh(t)
    pair = []
    for side in (1, -1):
        weight = np.maximum(side * vals, 0.0)
        assert 0.48 < weight.sum() < 0.481
        pair.append((basis * (weight / weight.sum())) @ basis.conj().T)
    return pair


def rates(y):
    return np.rint(UNIT * np.array(y)).astype(int).tolist()


def observe(s, v, steps, wait, price, joined, rho):
    x = v @ rho @ v.T
    out = {}
    for name, last in (("joined", steps[2]), ("isolated", wait)):
        flight = x
        events = []
        for t in range(6):
            word = flight.diagonal().real
            lower = word @ (np.array(s.words) == 5)
            costs = word @ (np.array(s.fluxes) ** 2) / 36
            odd = (1 - np.array([np.trace(flight[j]).real for j in s.swaps])) / 2
            events.append(dict(lower=rates(lower), square=rates(costs), odd=rates(odd)))
            gate = last if t % 3 == 2 else steps[t % 3]
            flight = gate @ flight @ gate.conj().T
        out[name] = events
    out["isolated_price_yes"] = rates(np.trace(rho @ price).real / 8)
    out["stationary"] = rates(np.diag(joined.conj().T @ x @ joined).real)
    return out


def read(mounted=False):
    chart = f.e.m.route(12, mounted)
    ref = Path(f.__file__).with_suffix(".json").read_bytes()
    raw = json.loads(ref)
    assert all(raw[k] == v for k, v in chart.items())
    assert raw["manifest"] == f.e.m.source(mounted)[0]["manifest_sha256"]
    assert np.argsort(chart["priorities"][:5]).tolist() == [4, 3, 0, 1, 2]
    s, a, v, words = setup()
    price, phases, steps, wait, cols = controls(s, a, v)
    matrix, m = span(s, v, words, steps)
    all_prices(matrix, cols, a.words)
    plus, minus = witness(matrix, price)
    return dict(
        holders=chart["holders"][:6],
        priorities=chart["priorities"][:5],
        manifest=raw["manifest"],
        source_sha256=sha256(ref).hexdigest(),
        links=list(map(list, LINKS)),
        unit=UNIT,
        local_prices=rates(phases),
        plus=observe(s, v, steps, wait, price, m, plus),
        minus=observe(s, v, steps, wait, price, m, minus),
    )


verify = replay("plus", "minus", "local_prices")

if __name__ == "__main__":
    f.e.cli(read, __file__, verify=verify)
