"""Hold out a coherent full-rank split on all 400 double-vacancy layouts."""

import numpy as np

from . import bridge_cost as b


def test_entangled_bridge():
    data, _, _ = b.e.m.sector(12)
    w, _, _, cuts = data
    gap = (w[:, 5] == 0) & (w[:, 6] == 0)
    ix = np.flatnonzero(gap & (cuts[:, 5] == 0) & ((w[:, :5] == 4).sum(1) == 1))
    assert ix.size == 400
    # Lexical order makes the two side labels the rows and columns.
    assert (
        np.unique(w[ix, :5], axis=0).shape[0]
        == np.unique(w[ix, 7:], axis=0).shape[0]
        == 20
    )
    rng = np.random.default_rng(7320)
    z = (rng.normal(size=400) + 1j * rng.normal(size=400)) * np.where(
        w[ix, 4] == w[ix, 7], 5, 1
    )
    z /= np.linalg.norm(z)
    assert np.count_nonzero(z) == 400 and np.linalg.matrix_rank(z.reshape(20, 20)) == 20
    swaps, d = b.e.projection()
    v = np.zeros((len(w), 5, 1), complex)
    v[ix, :, 0] = z[:, None] * d
    turns = [np.eye(5) - (1 + 1j) * (np.eye(5) - s) / 2 for s in swaps]
    gates = [b.e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
    layers = b.e.m.route(12, False)["layers"]

    def step(t, j):
        t *= phase
        for k in layers[j]:
            gates[k](t)

    joint = np.zeros((3, 3))
    for i, a in enumerate(b.CHARGES):
        t = v.copy()
        t[cuts[:, 3] != -a] = 0
        step(t, 0)
        step(t, 1)
        for j, c in enumerate(b.CHARGES):
            joint[i, j] = np.linalg.norm(t[cuts[:, 7] == c]) ** 2
    assert abs(joint.sum() - 1) < 1e-14

    for j in range(3):
        step(v, j)
    # Read the odd projector independently via a calibrated exchange with
    # the field suppressed on a separate copy. ||(U-I)v||² = 2 Pr(odd).
    t = v.copy()
    b.e.m.gate(5, (*data[:3], np.zeros_like(cuts)), turns)(t)
    odd = np.linalg.norm(t - v) ** 2 / 2
    step(v, 3)
    transfer = np.linalg.norm(v[cuts[:, 5] != 0]) ** 2
    rates = np.array([b.predict(*ab) for ab in b.PAIRS])
    np.testing.assert_allclose(
        joint.ravel() @ rates, [odd, transfer], atol=2e-14, rtol=0
    )
    product = np.outer(joint.sum(1), joint.sum(0))
    # Keeping the early marginals but discarding which answers came together fails.
    np.testing.assert_allclose(
        [odd, transfer], [0.33844543, 0.25550124], atol=1e-8, rtol=0
    )
    assert np.all(product.ravel() @ rates - [odd, transfer] > [0.010, 0.014])
