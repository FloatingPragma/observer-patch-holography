"""Check switch readings through two-index amplitudes and whole occupied phases."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import flight


SAVED = json.loads(Path(flight.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(flight.read(), SAVED)


def test_gates():
    for row in SAVED["trials"]:
        q = np.pi / row["denominator"] * (1 if row["direction"] == "inward" else -1)
        x = np.arange(44)

        def pulse(c, k):
            v = np.where(abs(x - c) < 4, np.sin(np.pi * (x - c + 4) / 8), 0)
            return v * np.exp(1j * k * x) / np.linalg.norm(v)

        a = np.outer(pulse(15, q), pulse(28, -q))
        a = a - a.T
        prices = []
        for i, reading in enumerate(row["sums"]):
            odd = both = 0.0
            for e in SAVED["layers"][i % 5]:
                # Antisymmetric coordinates. Exclude the two occupied columns
                # when projecting the single-occupancy part onto the odd sign.
                mask = (x != e) & (x != e + 1)
                odd += np.linalg.norm(a[e, mask] - a[e + 1, mask]) ** 2 / 2
                both += abs(a[e, e + 1]) ** 2
                if i == 60:
                    continue
                u = np.array([[1 - 1j, 1 + 1j], [1 + 1j, 1 - 1j]]) / 2
                pair = slice(e, e + 2)
                a[pair, mask] = u @ a[pair, mask]
                a[mask, pair] = -a[pair, mask].T
                if row["model"] == "free":
                    a[pair, pair] *= -1j
            np.testing.assert_allclose(reading, [odd, both], atol=1e-13, rtol=0)
            prices.append(np.pi / 2 * (odd + both * (row["model"] == "free")))
        work = np.diff(prices)
        assert abs(work.sum() - row["net"]) < 1e-12
        assert abs(abs(work).sum() - row["supplied"] - row["returned"]) < 1e-12
        assert max(prices) <= np.pi and row["net"] > 0


def test_omissions():
    slow = SAVED["trials"][2]
    assert slow["net"] - slow["last_switch"] < -0.017
    assert SAVED["trials"][6]["sign_only_net"] < 0.051
    assert SAVED["trials"][6]["net"] > 0.062
