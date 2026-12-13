"""Use charge-square and exchange-odd receipts, keeping every prepared launch."""

import json
from pathlib import Path

import numpy as np

from . import nine_balance as nb

RAW = json.loads(Path(nb.__file__).with_suffix(".json").read_bytes())
UNIT = RAW["unit"]


def test_registered_guide_and_spectral_enclosures():
    assert UNIT == 10**9 and RAW["launches"] == ["N", "P", "+", "+i", "-i"]
    assert 4 * 172 / 108 + 9 * np.pi / 2 < 21
    assert np.sqrt(2) / 0.995 < 1.422 and 42 * 1.422 < 65
    assert np.sqrt(2) * 3e-7 * 42 < 0.00002
    assert np.arcsin(6.1e-7 / 0.00729) < 0.00009
    nb.verify(nb.read(), RAW)


def ledger():
    all_stops = []
    for sweep in RAW["delayed"]:
        d = np.zeros(5)
        for setting, links in zip(sweep, RAW["layers"], strict=True):
            square, odd = np.array(setting["square"]), np.array(setting["odd"])
            assert square.shape == (9, 5) and odd.shape == (len(links), 5)
            assert np.all((0 <= square) & (square <= UNIT * 36))
            assert np.all((0 <= odd) & (odd <= UNIT))
            d += (square.sum(0) / 108 + np.pi / 2 * odd.sum(0)) / UNIT
        all_stops.append(d)
    return np.array(all_stops)


def traceless(a):
    n, p, plus, pos, neg = a.T
    assert np.max(abs(n + p - pos - neg)) < 1e-7
    return np.array([(n - p) / 2, plus - (n + p) / 2, (neg - pos) / 2])


def test_minimum_final_delay_and_fixed_protocol():
    assert RAW["delays"] == [0, 2, 4, 7] and RAW["weights"] == [29, 23, 50, 29]
    d = ledger()
    f = 32 * np.array(RAW["stationary"]) / UNIT
    b = traceless(d - f)
    # Separating plane for every mixture from zero through six.
    axis = np.array([-0.34, 0.224, 1])
    assert max(axis @ b[:, :7]) < -0.0037
    assert np.linalg.norm(axis) * 0.0008 < 0.00087
    # Inradius at the origin of the four-point convex hull.
    cols = b[:, RAW["delays"]]
    inverse = np.linalg.inv(np.vstack([np.ones(4), cols]))
    assert min(inverse[:, 0] / np.linalg.norm(inverse[:, 1:], axis=1)) > 0.0018
    weights = np.array(RAW["weights"]) / 131
    assert np.linalg.norm(cols @ weights) < 0.00003
    assert 2 * (0.00003 + 0.0008) < 0.0017
    # The local measurements also distinguish the complex choices.
    meters = weights @ d[RAW["delays"]]
    np.testing.assert_allclose(meters - f, -2.528, atol=0.0001, rtol=0)
    assert 0.04390 < meters[0] - meters[1] < 0.04391
    assert 0.02247 < meters[3] - meters[4] < 0.02248
    # A single direct sweep at either of these delays reverses N versus P.
    assert np.max((d[:, 0] - d[:, 1])[[4, 7]]) < -0.024
    assert np.max(d) < np.min(f) - 2


def test_terminal_allocation_and_unchanged_inventory():
    held, total, cut, swap = [
        np.array(RAW[k]) * 32 / UNIT for k in ("held", "stationary", "cut", "swap")
    ]
    assert held[0] - held[1] > 0.1896 and held[3] == held[4]
    for price in (total, cut, swap):
        assert np.hypot(*traceless(price)[1:]) < 0.012
    assert cut[0] - cut[1] + 0.0014 < -0.004
    assert swap[0] - swap[1] + 0.0014 < -0.006
    assert total[0] - total[1] - 0.0014 > 0.0425
    assert total[3] - total[4] - 0.0014 > 0.021
    # Off-diagonal term vanishes on marking. Both sign choices give the same mixture.
    assert abs((total[3] + total[4]) - (total[0] + total[1])) < 1e-7
    assert abs((held[0] - held[1] - total[0] + total[1]) - 0.145784) < 1e-6


def test_finite_delays_by_whole_matching_exponentials():
    # Bypass the factored rotations and compare pre-visit generator means
    # on all five settings with the accumulated local report predictions.
    from scipy.sparse.linalg import expm_multiply

    g = nb.s.Guide()
    pair = np.column_stack([nb.nine.bank(c)[0] for c in (4, 5)])
    costs = [g.generator(layer) for layer in nb.s.LAYERS]
    y = pair
    for h in costs[:3]:
        y = expm_multiply(-1j * h, y)
    a, b = y.reshape(-1, 5, 2)[g.data[0][:, 9] == 5].reshape(-1, 2).T
    pair[:, 1] *= np.exp(-1j * np.angle(np.vdot(a, b)))
    v = pair @ nb.SETTINGS
    for expected in ledger():
        d = np.zeros(5)
        for h in costs:
            d += ((h @ v) * v.conj()).sum(0).real
            v = expm_multiply(-1j * h, v)
        assert np.hypot(*traceless(d)[1:]) < 0.1
        np.testing.assert_allclose(d, expected, atol=1e-8, rtol=0)
