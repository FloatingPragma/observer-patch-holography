"""Check both senses of each tour with sharp records and with free legs."""

import json
from pathlib import Path

import numpy as np

from . import circuit


def test_tours():
    data = circuit.experiment()
    assert data == json.loads(Path(__file__).with_name("tours.json").read_bytes())
    assert len(data["readings"]) == 72
    for row in data["readings"]:
        k, tips, mark, reverse = (row[x] for x in ("length", "tips", "mark", "reverse"))
        # The registered centre visits arms 3, 2, 1 in order.
        fast = ((tips[1]-tips[0]) % (3*k) == 2*k) != reverse
        assert row["services"] == 3*k+int(not fast)
        assert row["turns"] == [1 if fast else 2]*3
        assert row["counts"] == 3*row["services"]
        assert row["counts"]-sum(row["turns"]) == 3*(3*k-1)
        s = circuit.prepare(k, tips[0], mark, reverse)
        _, _, _, p = circuit.direct(s, tips)
        lo, hi = circuit.interval(row["hits"])
        assert 0 < lo <= p <= hi
        if mark == 4:
            np.testing.assert_allclose(p, 2.**(-6*k-(0 if fast else 3)), rtol=2e-12, atol=0)
        for sharp in (False, True):
            p_bins = circuit.return_bins(s, tips, sharp=sharp)
            counts = row["sharp" if sharp else "tips_only"]
            assert len(counts) == 14 and sum(counts) == circuit.N
            services = np.flatnonzero(counts[:-1])[0]
            assert services == np.flatnonzero(p_bins)[0]
            probability = p_bins[services]
            assert services == row["services"]
            np.testing.assert_allclose(p, probability, rtol=2e-12, atol=0)
