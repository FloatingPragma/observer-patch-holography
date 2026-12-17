"""Checks of the detector record, independent propagation and the two-clock contrast."""

import json
from math import cos, pi, sqrt

import numpy as np
import pytest

from ... import dynamics as v5
from . import compare as c


@pytest.fixture(scope="module")
def record():
    return c.report()


def test_portable_receipt(record):
    def compare(x, y):
        if isinstance(x, dict):
            assert x.keys() == y.keys()
            for k in x:
                compare(x[k], y[k])
        elif isinstance(x, (list, tuple)):
            np.testing.assert_allclose(x, y, rtol=0, atol=2e-10)
        elif isinstance(x, float):
            assert x == pytest.approx(y, abs=2e-10, rel=0)
        else:
            assert x == y

    compare(record, json.loads((c.HERE / "readings.json").read_text()))


def propagate(layers, source, j, e, question=None, g=pi / 4):
    """Independent two-amplitude formula. No sector or generator matrices."""
    # With the tag at n, it has crossed each intervening link once net.
    prices = []
    for n in range(4):
        reading = [
            int(i == 1) * e + j * (int(i < n) - int(i < source)) for i in range(3)
        ]
        prices.append(sum(v * v for v in reading) / 108)
    vectors = [np.eye(4, dtype=complex)[source]]
    probabilities = [abs(vectors[0]) ** 2]
    for step in range(1, c.STOPS + 1):
        for v in vectors:
            before = v.copy()
            v *= np.exp(-1j * np.array(prices))
            for i in layers[(step - 1) % len(layers)]:
                d = (prices[i + 1] - prices[i]) / 2
                w = sqrt(g * g + d * d)
                phase = np.exp(-1j * (g + prices[i] + d))
                block = np.array([[-d, -g], [-g, d]])
                v[i : i + 2] = (
                    phase
                    * (cos(w) * np.eye(2) - 1j * np.sinc(w / pi) * block)
                    @ before[i : i + 2]
                )
        if question and question[1] == step:
            i = question[0]
            hit = np.zeros(4, complex)
            hit[i] = vectors[0][i]
            vectors[0][i] = 0
            vectors.append(hit)
        probabilities.append(sum(abs(v) ** 2 for v in vectors))
    return np.array(probabilities)


def test_four_outgoing_and_return_readings(record):
    for route, arms in record["trials"].items():
        if route == "via_A1":
            timing = {"C": [(1, 4), (2, 7)], "T": [(5, 9), (3, 6)]}
            layers = [(0,), (1,), (2,)]
        else:
            timing = {"C": [(2, 4), (3, 6)], "T": [(3, 6), (2, 4)]}
            layers = [(1,), (0, 2)]
        reg = record["registration"][route]
        assert reg["projected"][1] == reg["projected"][2]
        assert reg["local_counts"][1] != reg["local_counts"][2]
        for field, values in arms.items():
            for j, pair in values.items():
                for side, b in pair.items():
                    origin = 0 if side == "C" else 3
                    args = layers, origin, int(j), int(field)
                    ref = propagate(*args)
                    np.testing.assert_allclose(
                        b["control"], ref[:, origin], atol=3e-14, rtol=0
                    )
                    assert np.allclose(propagate(*args, g=0)[:, origin], 1)
                    for i, name in enumerate(("A", "F"), 1):
                        m = b["mirrors"][name]
                        n, r = timing[side][i - 1]
                        assert (m["first"], m["reply"]) == (n, r)
                        assert np.max(ref[:n, i]) == 0
                        assert ref[n, i] == pytest.approx(m["outgoing"], abs=3e-14)
                        assert m["outgoing"] > 0.24
                        ab = propagate(*args, (i, n))
                        np.testing.assert_allclose(
                            m["with_question"], ab[n:, origin], atol=3e-14, rtol=0
                        )
                        assert np.allclose(
                            ab[:r, origin], ref[:r, origin], atol=1e-13, rtol=0
                        )
                        assert abs(ab[r, origin] - ref[r, origin]) > 0.012
                        np.testing.assert_allclose(
                            propagate(*args, (i, n - 1)), ref, rtol=0, atol=3e-14
                        )


def test_registered_terminal_bank(record):
    for name, reg in record["registration"].items():
        order = reg["order"]
        edges = [(i, i + 1) for i in order]
        for label in (4, 5):
            word = [1] * 4
            word[-1] = label
            primary = v5.primary(word, edges, [4 * int(i == 1) for i in order])
            rec = record["trials"][name]["4"][str(1 - v5.Q[label])]["T"]
            for n, want in enumerate(rec["control"]):
                dist = v5.distribution(v5.release(primary, edges, n))
                got = sum(p for (w, _), p in dist.items() if w[-1] == label)
                assert abs(want - got) < 3e-14


def test_masked_transfer_and_limit(record):
    for field in c.FIELDS:
        r = record["transfer"][str(field)]
        low, high = r["interval"]
        assert low <= field <= high and high - low < 0.045
        assert abs(r["electric"] - field) < 1e-10
        assert abs(r["price"] - field**2 / 18) < 1e-10
        np.testing.assert_allclose(r["target"], r["read"], rtol=0, atol=1e-13)
        np.testing.assert_allclose(
            r["read"], record["transfer"][str(-field)]["read"][::-1], rtol=0, atol=1e-13
        )
        if field in c.HOLD:
            assert abs(r["read"][1] - r["read"][0]) > 5.9e-5
    # One direction and a single contrast have a reflection ambiguity.
    for a, b in ((-6, 2), (-4, 0)):
        xs = [record["trials"]["via_A1"][str(e)]["4"] for e in (a, b)]
        assert abs(c.ratio(xs[0]["C"]) - c.ratio(xs[1]["C"])) < 1e-14
        assert abs(c.ratio(xs[0]["T"]) - c.ratio(xs[1]["T"])) > 1e-3
