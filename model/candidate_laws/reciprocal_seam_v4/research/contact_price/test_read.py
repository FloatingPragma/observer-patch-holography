"""Independent tests of the dictionary, charge weighting, detector and ambiguity."""

import json
from pathlib import Path
from collections import Counter
import numpy as np
import pytest
from ...runner import check
from ..occupied_exchange import nine
from ..tie_code.study import signed
from . import read


def receipt():
    return json.loads(Path(read.__file__).with_suffix(".json").read_text())


def test_replay_and_predictions():
    x = receipt()
    check(read.read(), x)
    y = json.loads(Path(nine.__file__).with_suffix(".json").read_text())
    assert x["rim_manifest_sha256"] == y["manifest_sha256"]
    for law, row in x["prices"].items():
        old = y["cases"]["quiet"]
        n, p = (old[law + "_" + label] for label in ("N", "P"))
        gap = row["total_difference"]
        assert abs(gap - (p["full_mean"] - n["full_mean"])) < 1e-12
        assert (
            abs(row["without_return_link"] - p["active_mean"] + n["active_mean"])
            < 1e-12
        )
        assert row["max_path"] == 4 and row["additional_checks"] == 32
        # One unmeasured offset on the active nine reverses the electric comparison.
        if law == "electric":
            assert gap > 0 > gap - 0.25
    assert abs(x["weak"]["electric"]["quadratic_prediction"] - 22 / 108) < 1e-12


def test_minimality():
    for law, row in receipt()["prices"].items():
        table = {(a, b): v for a, b, v in row["table"]}
        keys = sorted(table)
        mat = []
        for r in row["contacts"]:
            x = tuple(r["start"])
            y = read.turn(x, r["stock"])
            mat.append([int(k == read.key(y)) - int(k == read.key(x)) for k in keys])
        assert np.linalg.matrix_rank(mat) == len(keys) - 1 == 23
        assert np.linalg.matrix_rank(np.asarray(mat)[:-1]) == 22
        if law == "electric":
            assert min(r["transfer"] for r in row["contacts"]) > 0.497


def test_full_signed_order_count():
    c = Counter()
    # Use each full word without lumping the colour orders.
    for p in (False, True):
        for w, a in signed(p).items():
            x = y = 0
            for t in w:
                x += 1 if t <= 3 else -3 * int(t == 5)
                y += 1 if t <= 3 else -3 * int(t == 4)
                c[max((x, y), (-x, -y))] += (1 if p else -1) * a * a
    diffs = receipt()["weight_differences"]
    assert sum(1 for k in c.values() if k) == 2 * len(diffs)
    for x, y, k in diffs:
        assert c[x, y] == 48 * k and c[max((y, x), (-y, -x))] == -48 * k
    for law in ("electric", "fourth"):
        delta = sum(k * read.price(x, law) for x, k in c.items()) / 7776
        predicted = receipt()["weak"][law]["quadratic_prediction"]
        if law == "electric":
            assert abs(predicted - delta) < 1e-12
        else:
            assert abs(predicted - delta) > 0.03


def test_phase_and_scale_controls():
    with pytest.raises(ValueError):
        read.decode(0, 0.5)
    for x in ((0, 0), (1, 1), (2, 2)):
        p, odd = read.terminal(x, 1)
        assert read.decode(p, 0.5) == 0 and abs(odd - 0.5) > 1e-3
    x = receipt()["unit_probe"]
    np.testing.assert_allclose(x["electric"]["curvature"], 1, rtol=0, atol=1e-12)
    assert max(x["fourth"]["curvature"]) > 2.5
    # A weak shift can be absent on the one-colour probe.
    np.testing.assert_allclose(
        x["electric"]["probes"], x["mean"]["probes"], rtol=0, atol=1e-12
    )
    assert read.terminal((0, 0), 5, "electric") != read.terminal((0, 0), 5, "mean")
