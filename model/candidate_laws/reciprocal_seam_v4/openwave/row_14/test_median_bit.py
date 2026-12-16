"""Check terminal decoding and exact charge-blind symmetry on the full guide."""

import json

import numpy as np
from scipy.sparse import csr_matrix, eye, kron

from . import median_bit as m


def test_address_and_symmetry():
    for c in (4, 5):
        g, x, q = m.r.apparatus(c)
        words, _, _, cuts = g.data
        charge = np.diff(cuts, prepend=-q, axis=1)
        shells, uniform, ambiguous = m.terminal(charge, words == 0)
        occupied = np.where(words != 0)[1].reshape(-1, 9)
        distance = abs(np.arange(10) - occupied[:, 4:5])
        full = np.stack([(charge * (distance == i)).sum(1) for i in range(6)], axis=1)
        np.testing.assert_array_equal(full, 3 * shells)

        # Independently pool by identical terminal electric words.
        _, ix = np.unique(cuts, axis=0, return_inverse=True)
        ix = ix.reshape(-1)
        k = x.shape[1]
        assert np.all(np.bincount(ix) == k)
        grouped = shells[ix.argsort()].reshape(-1, k, 6)
        np.testing.assert_allclose(grouped.mean(1)[ix], uniform, atol=1e-14)
        np.testing.assert_array_equal(np.ptp(grouped, axis=1)[ix] > 0, ambiguous)
        iso = csr_matrix((np.ones(len(ix)), (np.arange(len(ix)), ix)))
        # Integer all-ones blocks commute with each individual swap and cut.
        j = kron(iso @ iso.T, eye(5), format="csr")
        assert (j @ j - k * j).nnz == 0
        for swap, _ in g.gates:
            assert (swap @ j - j @ swap).nnz == 0
        np.testing.assert_allclose(j @ x, x @ np.ones((k, k)), atol=1e-13)


def test_signed_release():
    actual = m.report()
    saved = json.loads(m.OUT.read_text())
    for key in ("wiring", "held_left", "unit", "arms", "centre_outcomes"):
        assert actual[key] == saved[key]
    for name in "NP":
        for j in ("11", "20"):
            record = actual[name][j]
            for key, v in record.items():
                np.testing.assert_allclose(v, saved[name][j][key], rtol=0, atol=50)
            mean = np.array(record["shells"]) / m.UNIT
            rates = np.array(record["centre_rates"]) / m.UNIT
            np.testing.assert_allclose(
                mean[:, 0], rates[:, 2] / 3 - rates[:, 0], atol=2e-8
            )
            blind = np.array(record["charge_only_uniform"]) / m.UNIT
            np.testing.assert_allclose(blind[0], blind[1], atol=1e-8)
            np.testing.assert_allclose(blind[2], mean[2], atol=1e-8)
            bounds = np.array(record["charge_only_envelope"]) / m.UNIT
            assert np.all(mean >= bounds[:, 0] - 1e-8)
            assert np.all(mean <= bounds[:, 1] + 1e-8)
            assert bounds[4, 0] > 0.055
            if j == "11":
                if name == "N":
                    assert bounds[2, 1] < -0.0304 and bounds[4, 0] > 0.157
                sign = 1 if name == "N" else -1
                assert sign * mean[0, 0] > 0.0089
                assert sign * mean[1, 0] < -0.0078
                assert blind[0, 0] > 0
            else:
                centre, two, four = np.array(record["all_rank_bounds_0_2_4"]) / m.UNIT
                assert centre[0] > (0.0048 if name == "N" else 0.065)
                assert four[0] > 0.260
                if name == "N":
                    assert two[-1] < -0.189
