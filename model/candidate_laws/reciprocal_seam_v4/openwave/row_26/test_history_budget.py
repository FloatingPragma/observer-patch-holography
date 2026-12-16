"""Direct old-word probabilities, completion envelopes and post-read supports."""

from itertools import product
import json
import numpy as np

from . import history_budget as h


def test_budget_and_sharpness():
    data = h.receipt()
    saved = json.loads(h.OUT.read_text())
    for t in (1, 5):
        ops = h.ep.src.histories(2, (0, t))
        for key, d in h.ep.differences().items():
            row = data[str(t)]["arms"][key]
            old = saved[str(t)]["arms"][key]
            for field in ("minimum_K", "minimum_K_beyond_bit"):
                assert row[field] == old[field]
            loss = h.ep.arm(d, h.ep.LOW) - h.ep.arm(d, h.ep.HIGH)
            dp = np.einsum("aij,ji->a", ops, loss).real
            assert abs(abs(dp).sum() / 2 - row["tv"]) < 1e-13
            # Search all integer tables with each word retained.
            for k in (2, 3):
                best = max(dp @ np.log(w) for w in product(range(1, k + 1), repeat=4))
                assert abs(best - np.log(k) * row["tv"]) < 1e-13
    assert data["5"]["arms"]["F"]["minimum_K_beyond_bit"] == "79"
    assert data["5"]["arms"]["minus_V0"]["minimum_K_beyond_bit"] == "6"


def test_terminal_inclusions_and_native_followup():
    for t, rank in ((1, 6), (5, 8)):
        assert h.ranks(t) == [10, rank, rank, 10]
        # Three further sharp readings allow seven words for every prefix.
        ops = h.ep.src.histories(2, [0, t, t + 1, t + 2, t + 3])
        possible = np.trace(ops, axis1=1, axis2=2).real > 0
        assert np.all(possible.reshape(4, -1).sum(axis=1) == 7)
