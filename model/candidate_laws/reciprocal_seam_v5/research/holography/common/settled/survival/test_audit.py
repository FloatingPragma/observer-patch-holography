"""Pathwise checks independent of the occupation solver and aggregate sampler."""

from itertools import product
from math import exp, pi

import numpy as np

from . import audit as a


def test_small_words_and_full_depth():
    for d in (1, 3):
        h, g = a.integers(d)
        for i in range(1, a.N):
            for length, target in ((d, h), (d + 1, g)):
                total = 0
                for word in product((-1, 0, 0, 1), repeat=length):
                    pos = i + np.cumsum(word)
                    total += int(np.all((pos > 0) & (pos < a.N)))
                assert total == target[i]
    v, mass, loss, _ = a.expected(2 * a.N**2)
    aperture = np.cos(pi * np.arange(1, a.B) / (2 * a.N))
    for signs, target in (((1, 1), (0.5, 0.5, 1)), ((1, -1), (0.5, 0.5, 0))):
        m = a.drops(signs @ v, mass, 1 / loss, aperture)
        np.testing.assert_allclose(m, np.array(target) * (3 / pi), atol=1e-12)


def test_replay():
    data = a.run()
    assert (
        data["marked_ac_sha256"]
        == "61787863e33173d24757c87b3831166fadaa69ef17a6c1562ee25383d819dfc7"
    )
    for trace in data["proposals"]:
        for text in trace["strings"]:
            marks = text.split()
            x = trace["site"]
            for pair in marks:
                assert 0 < x < a.N
                x += int(pair[0] == "A") - int(pair[1] == "A")
            assert len(marks) == trace["length"] or x in (0, a.N)
    runs = data["runs"]
    assert data["pairs"] == data["calibration"]["raw_pairs"] + sum(
        row["raw_pairs"] for row in runs.values()
    )
    for case, row in runs.items():
        n = 2 * row.get("M", a.M)
        width = 0.095 if case == "full_depth" else 0.024
        assert 2 * exp(-2 * n * width**2) < 0.00021
        assert abs(row["joint"] - row["predicted_joint"]) < width
        totals = np.array(row["offered_accepted_used"])
        assert np.all(totals[:, 0] >= totals[:, 1])
        assert np.all(totals[:, 1] >= totals[:, 2])
        assert np.array_equal(np.sum(row["visits"], axis=(0, 1)), totals[:, 2])
    for mode in ("transfer", "loading"):
        base = runs["survive"][mode]
        for log in base["logs"]:
            np.testing.assert_allclose(
                np.array(log["q"]), np.array(log["votes"]) / np.array(log["offered"])
            )
            weak = (
                (np.array(log["q"]) - 0.5)
                * np.array(log["offered"])
                / (a.DILUTION * np.array(log["reference"]))
            )
            np.testing.assert_allclose(weak, log["weak"])
        np.testing.assert_allclose(base["response"], base["forecast"], atol=0.08)
    assert runs["survive"]["loading"]["constant_clock"][2] < 0.30
    assert runs["reflect"]["loading"]["response"][2] > 1.3
