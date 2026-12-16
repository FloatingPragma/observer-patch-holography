"""Check the exact span and independently propagate the supplied branches."""

import json
import numpy as np

from . import local_layers as c

n = c.n


def test_certificate():
    got = c.report()
    assert got["through_five"] == [[81, 82], [138, 139], [141, 142]]
    assert got["through_six_three_reads"] == [[90, 91], [133, 134], [163, 165]]
    assert got["four_reads_centre"] == [197, 197]
    raw = json.loads(c.OUT.read_text())
    for k in ("contrasts", "scores"):
        for t, v in got[k].items():
            np.testing.assert_allclose(v, raw[k][t], atol=2e-12, rtol=0)
    assert np.all(np.array(got["range_sums"]) < [1879, 307])


def test_ordinary_branches():
    a = n.ID[0]
    d = n.swap(2) @ a
    arms = [
        np.stack([n.swap(3) @ n.T[2] @ x, n.swap(1) @ n.T[2] @ y])
        for x, y in [(d, a), (a, d)]
    ]
    change = (arms[0].T @ arms[0].conj() - arms[1].T @ arms[1].conj()) / 2
    assert np.array_equal(change, c.dipole())
    even = (change + change[::-1, ::-1]) / 2
    outer = np.array(list(n.basis([0, 1, 4, 5])))
    for u in (n.ID, n.B, n.F):
        v = u @ even @ u.conj().T
        assert not np.any(v.diagonal())
        assert not np.any(np.trace(np.concatenate([outer, n.P]) @ v, axis1=1, axis2=2))
    assert np.array_equal(np.trace(c.TARGET @ even, axis1=1, axis2=2), [0.5, -0.5])
    occ = np.array(n.WORDS)[:, 2] / 4
    counts = {}
    for key in c.TIMES:
        x = np.stack(arms)[:, None]
        for t in range(7):
            if t:
                x = x @ (n.B if t % 2 else n.A).T
            if str(t) in key:
                x = np.stack([x * (1 - occ), x * occ], axis=2).reshape(2, -1, 2, 20)
        law = (abs(x) ** 2).sum(axis=(2, 3)) / 2
        assert np.allclose(law.sum(axis=1), 1)
        p = law[0] - law[1]
        counts[key] = (p + p[::-1])[: len(p) // 2]
    np.testing.assert_allclose(c.infer(counts), [0.5, -0.5], atol=1e-11, rtol=0)
