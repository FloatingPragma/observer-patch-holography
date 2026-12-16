"""Independent preparation and free propagation on each registered contact list."""

import json

import numpy as np
from scipy.linalg import expm

from . import layer_current as c
from . import probe_guide as g


def test_registered():
    saved = json.loads(c.OUT.read_text())
    assert saved == c.report()
    entries = g.registration()
    assert list(entries) == saved["entries"]
    for sheet in entries.values():
        s, layers, launch, pos = g.open_guide(sheet, (), (), field=0)
        assert list(map(sorted, layers)) == [
            [(2, 3), (4, 5)],
            [(1, 2), (3, 4), (5, 6)],
        ]
        assert not np.any(s.electric)
        links = [s.edges.index(tuple(sheet[0][j : j + 2])) for j in range(5)]
        turns = [expm(-1j * s._generator([link])) for link in links]
        steps = [expm(-1j * s._generator(layer)) for layer in s.layers]
        a, d = launch[:, 0], launch[:, 1]
        arms = []
        for inputs in [(d, a), (a, d)]:
            out = []
            for j, x in zip([3, 1], inputs, strict=True):
                state = turns[j] @ turns[j] @ turns[2] @ x
                out.append(np.outer(state, state.conj()))
            arms.append(sum(out) / 2)
        for t, row in enumerate(saved["stops"]):
            for x, ref in zip(arms, [row["plus"], row["minus"]], strict=True):
                upper = x.diagonal().real @ (pos / 4)

                def odd(i, y):
                    return (1 - np.trace(y[s.swaps[links[i]]]).real) / 2

                rates = [odd(i, x) for i in range(5)]
                q = [2 * rates[0]]
                for j in range(4):
                    i, k = (j, j + 1) if (j + t) % 2 else (j + 1, j)
                    after = turns[i] @ x @ turns[i].conj().T
                    q.append(rates[i] + 2 * odd(k, after))
                q.append(2 * rates[-1])
                for key, obs in [("upper", upper), ("odd", rates), ("q", q)]:
                    np.testing.assert_allclose(obs, ref[key], rtol=0, atol=1e-13)
            step = steps[t % 2]
            arms = [step @ x @ step.conj().T for x in arms]


def test_closed_control():
    # Without pooling, exterior coherence 0044 vs 0404 reveals the branch.
    def outside(x):
        embedded = np.zeros((64, 64), complex)
        ix = [int("".join(str(k // 4) for k in word), 2) for word in c.n.WORDS]
        embedded[np.ix_(ix, ix)] = x
        return np.einsum("ijkljm->iklm", embedded.reshape((4,) * 6)).reshape(16, 16)

    def rho(x):
        return np.outer(x, x.conj())

    p, m = [list(c.branches(sign)) for sign in (1, -1)]
    paths = np.stack([rho(x) - rho(y) for x, y in zip(p, m, strict=True)])
    for t, gate in enumerate((c.n.B, c.n.A, c.n.B, c.n.A)):
        d = paths.mean(axis=0)
        if t == 1:
            assert [outside(z)[3, 5] for z in paths] == [0.5j, -0.5j]
        if t < 3:
            assert not np.any(outside(d))
        else:
            assert np.vdot(c.n.P[0], d) == -0.25
            assert np.vdot(c.stress.letter(2), d) == -0.25
        paths = gate @ paths @ gate.conj().T


def test_uniform_reference():
    # Weights out of forty, including four trials on the original preparation.
    extra = 2 * c.n.ID.copy()
    extra[0, 0] = 0
    extra[2, 2] = extra[4, 4] = 1
    x, y = [extra + 4 * c.prepare(sign) for sign in (1, -1)]
    np.testing.assert_array_equal(x + y, 4 * c.n.ID)
    for t, gate in enumerate((c.n.B, c.n.A, c.n.B, c.n.A)):
        if t < 3:
            for effect in c.n.basis([0, 1, 4, 5]):
                assert np.vdot(effect, x - 2 * c.n.ID) == 0
        else:
            assert np.vdot(c.stress.letter(2), x - y) == -1
        x, y = [gate @ z @ gate.conj().T for z in (x, y)]
