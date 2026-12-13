"""Independent two-word probabilities, attainable controls and delay sensitivity."""

from itertools import product
import json

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from model.candidate_laws.reciprocal_seam_v4.openwave.onset import pair

iv = MPIntervalContext()
iv.dps = 40
g = iv.pi / 4
w = iv.sqrt(g * g + iv.mpf(1) / 576)


def prob(n):
    return (g * iv.sin(w * n) / w) ** 2


def test_openings():
    saved = json.loads((pair.HERE / "pair.json").read_bytes())
    pair.check(pair.result(saved["source"]), saved)
    pairs = saved["source"]["pairs"]
    assert len(set(k for p in pairs for k in p["owners"])) == 26
    assert sum(p["electric"][0][7] < 0 for p in pairs) == 6
    for n, row in enumerate(saved["aligned"]):
        assert abs(prob(n) - row["changed"]) < 1e-13
        assert abs(prob(n) / (3 * iv.pi) - row["oriented"]) < 1e-13
    for n, v in zip([2, 3, 1], saved["changes"], strict=True):
        assert abs(prob(n) - v) < 1e-13
    assert abs(saved["marked_at_two"] - 2 * prob(1) * (1 - prob(1))) < 1e-13
    assert prob(2) - prob(3) - prob(1) > iv.mpf(".00219")
    assert prob(2) - 2 * prob(1) * (1 - prob(1)) > iv.mpf(".497")
    # A distribution over two consecutive flip bits fits the first three binary changes.
    table = [1 - prob(1) - prob(2) / 2, prob(2) / 2, prob(2) / 2, prob(1) - prob(2) / 2]
    assert all(t > 0 for t in table)
    for i, j, k in product(range(2), repeat=3):
        assert (i != j) <= (i != k) + (k != j)


def test_all_delays():
    c = iv.cos(2 * w)
    assert (2 + 2 * abs(1 + 2 * c)) / prob(1) < 8
    n = pair.HORIZON
    # Every pure delay, including one past the last stop.
    for delay in range(n + 1):
        inputs = [float(prob(max(0, j - delay)).mid) for j in range(1, n + 1)]
        np.testing.assert_allclose(
            pair.invert(inputs), np.arange(n) == delay, atol=1e-13, rtol=0
        )
    # Extreme perturbations of all measured probabilities.
    for signs in product([-1, 1], repeat=n):
        assert (abs(np.array(pair.invert(signs))) < 8 * np.arange(1, n + 1)).all()
