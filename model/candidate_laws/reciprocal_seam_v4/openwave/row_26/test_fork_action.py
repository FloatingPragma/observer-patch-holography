"""Exact compressed sign identities, calibration margin and a held coherent input."""

import json
import math

from flint import arb, arb_mat, ctx
import numpy as np

from . import fork_action as f


def test_active_price_and_four_labels():
    p, a, b, c, *joint = f.signs()
    eye = np.eye(4)
    j = f.fork.stress.frame(1)[1][2]
    assert np.array_equal(f.N.pull(f.CODE, f.N.Q), 5 * eye + 4 * a)
    assert np.array_equal(f.N.pull(f.CODE, j), 4 * (c - b) - np.diag([-1, 1, -1, 1]))
    assert np.array_equal(b + c, 7 * eye / 8)
    assert np.array_equal(2 * a, p)
    assert np.array_equal(a @ a, a / 2)
    assert np.array_equal(np.stack(joint), [a, a, (eye - p) / 2, (eye - p) / 2])

    # A stored source bit gives equal first-law and price slopes only for
    # the specified pooling. This also tests both deterministic endpoints.
    for x in [0, 0.25, 0.5, 0.8, 1]:
        rates = np.array([x, x, 1 - x, 1 - x]) / 2

        def entropy(k):
            return -sum(t * math.log(t) for t in k if t)

        assert abs(entropy(rates) - entropy([x, 1 - x]) - math.log(2)) < 1e-14
        k = x / 2
        delta = entropy([k, 1 - k]) - entropy([0.25, 0.75])
        slack = sum(t * math.log(t / ref) for t, ref in [(k, 0.25), (1 - k, 0.75)] if t)
        assert abs(delta + slack - math.log(3) * (k - 0.25)) < 1e-14


def test_calibrated_template_and_held_signs():
    data = json.loads(f.OUT.read_text())
    effects = f.panel()
    rates, mat = f.calibration(effects)
    np.testing.assert_allclose(rates, data["by_orientation"], atol=1e-13, rtol=0)
    np.testing.assert_allclose(mat, data["response"], atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        mat[:, :2].T,
        [-effects[:, 0, 1].imag, -2 * effects[:, 0, 1].real],
        atol=2e-13,
        rtol=0,
    )
    np.testing.assert_allclose(effects[:, :2, 2:], 0, atol=1e-13, rtol=0)
    # This enclosure is about the stored rate templates; compare the
    # numerical release separately above. A measured panel can replace it.
    with ctx.workprec(112):
        w = arb_mat(data["response"])
        assert w.det() < arb("-5e-8")
        inverse = w.inv()
        assert max(sum(abs(inverse[i, k]) for k in range(4)) for i in range(4)) < 515
        dual = arb_mat(f.CURRENT_ODD.tolist()) * inverse
        eta = 515 * 4 * arb("1e-6")
        for i, limit in enumerate([400, 150]):
            bound = sum(abs(dual[i, k]) for k in range(4)) / (1 - eta)
            assert bound < limit
            assert all(abs(dual[i, k]) - eta * bound > 1 for k in range(4))

    # Coherence across the two complementary sectors is allowed here.
    signs = f.signs()[1:4]
    plus = np.array([1, 1j, 1, -1]) / 2
    minus = np.array([1, -1j, 1, 1]) / 2

    def changes(e):
        return (plus.conj() @ e @ plus - minus.conj() @ e @ minus).real

    obs = changes(effects)
    j, p = np.array(data["current_odd"]) @ obs
    np.testing.assert_allclose(obs, data["held"]["raw_change"], atol=1e-13, rtol=0)
    np.testing.assert_allclose([2 * p, j], [1, 1], atol=1e-11, rtol=0)
    np.testing.assert_allclose(
        changes(signs), [p / 2, -j / 8, j / 8], atol=1e-11, rtol=0
    )
