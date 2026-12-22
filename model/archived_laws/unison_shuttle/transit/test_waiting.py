"""Endpoint, placement and optical-clock checks for Shuttle arrival intervals."""

from hashlib import sha256
import json

import numpy as np
import pytest

from . import debt, surveys, waiting

NAMES = ("717002", "818010", "919006", "1020040")
# Directed and reciprocal spread, line minimum, Euclidean minimum, control width.
BOUNDS = (
    (3, 4, 8, 5, 3.45),
    (4, 6, 9, 6, 3.70),
    (3, 4, 8, 6, 3.65),
    (4, 4, 8, 5, 3.75),
)
COMPLETE = ((9819, 7821), (9823,), (9821, 7819), (9820, 7825))
# Counts of complete early and late misses, plus incompatible censored labels.
MISSES = {
    ("717002", "later", "previous"): (4, 0, 0),
    **{
        ("717002", "later", k): (3, 0, 0)
        for k in ("2_static", "3_static", "3_growing", "3_shrinking")
    },
    ("919006", "later", "previous"): (0, 9, 0),
    ("1020040", "training", "3_shrinking"): (0, 34, 1),
    ("1020040", "later", "previous"): (0, 1, 0),
    ("1020040", "later", "3_growing"): (34, 0, 0),
    ("1020040", "later", "3_shrinking"): (0, 79, 0),
}


def report(index):
    data = json.loads((waiting.HERE / "waiting.json").read_bytes())
    first = json.loads((waiting.HERE / "timing.json").read_bytes())
    assert (
        data["plan"] == sha256((waiting.HERE / "WAIT_PLAN.md").read_bytes()).hexdigest()
    )
    assert data["scale"] == waiting.SCALE == 200000
    assert data["homes"] == first["stations"] == list(debt.HOMES)
    assert tuple(data["histories"]) == NAMES
    key = NAMES[index]
    row = data["histories"][key]
    archive, pin = surveys.ARCHIVES[index]
    assert archive == f"shuttle/L3-{key}/quiet"
    digest = sha256((pin / "manifest.json").read_bytes()).hexdigest()
    assert row["manifest"] == digest == first["histories"][key]["manifest"]
    if key == "818010":
        assert row["table"] == first["histories"][key]["table"]
    return row


@pytest.mark.parametrize("index", range(4))
def test_spreads_obstruction_and_attainment(index):
    fit = report(index)["fit"]
    bounds = debt.saved(fit)
    directed, reciprocal, line, minimum, _ = BOUNDS[index]
    assert (
        fit["directed"] == directed == np.max(np.subtract(fit["large"], fit["small"]))
    )
    assert fit["reciprocal"] == reciprocal == max(h - f for h, f in bounds)
    s, c, value = debt.WITNESSES[NAMES[index]]
    assert s == minimum - 1
    assert debt.check(bounds, s, c) == value > 0
    assert debt.find(bounds) == (s, c, value)
    assert debt.line_minimum(bounds)[0] == line
    debt.attained(bounds, waiting.SCALE, fit["models"], line, minimum)


@pytest.mark.parametrize("index", range(4))
def test_predictions_and_counts(index):
    row = report(index)
    _, plane, space = row["fit"]["models"]
    assert ("later" in row) == (index != 1)
    for period, complete in enumerate(COMPLETE[index]):
        part = ("training", "later")[period]
        n = np.arange(501, 901) if period else np.arange(1, 501)
        scores = row[part]
        assert set(scores) == {
            "previous",
            "1_static",
            "2_static",
            "3_static",
            "3_growing",
            "3_shrinking",
        }
        for k, v in scores.items():
            early, late, excluded = MISSES.get((NAMES[index], part, k), (0, 0, 0))
            assert v["complete"] == complete
            assert v["censored"] == 20 * len(n) - complete
            assert (v["early"], v["late"], v["excluded"]) == (early, late, excluded)
            assert v["max_early"] == int(early > 0)
            assert v["max_late"] == int(late > 0)
            width = (
                BOUNDS[index][4]
                if k == "previous"
                else 1 + row["fit"]["models"][int(k[0]) - 1]["wait"]
            )
            assert v["mean_width"] == width

        static = waiting.predictions(space, 0, n)
        np.testing.assert_array_equal(waiting.predictions(plane, 0, n), static)
        changes = (0, 0) if index != 3 else ((878, 1148), (4800, 2400))[period]
        for sign, count in zip((-1, 1), changes, strict=True):
            a, b = waiting.predictions(space, sign, n)
            assert np.count_nonzero(a != static[0]) == count
            assert np.all(b - a == space["wait"])


def test_training_cut_and_censor_control():
    # A synthetic delivery missing past label 500 demands a lag of at least
    # 501-n. Give only one direction such a dropout near the training edge.
    n = np.arange(1, 501, dtype="<i2")
    raw = np.tile(n[:, None, None], (1, 5, 5))
    raw[:, 0, 1] += 2
    raw[:, 1, 0] += 3
    raw[495:, 0, 1] = 509
    with pytest.raises(ValueError):
        waiting.limits(raw)
    clipped = np.minimum(raw, 501)
    small, large = waiting.limits(clipped)
    assert (small[0, 1], large[0, 1]) == (2, 5)
    assert debt.endpoints(clipped) == debt.saved({"small": small, "large": large})
    low = np.tile(n[:, None, None], (1, 5, 5))
    high = low + large
    assert waiting.check(raw, 1, 500, (low, high))["excluded"] == 0
    high[:, 0, 1] -= 1
    assert waiting.check(raw, 1, 500, (low, high))["excluded"] == 1
    clipped[:, 0, 1] = 501
    with pytest.raises(ValueError):
        waiting.limits(clipped)


def test_first_optical_close_includes_exact_endpoint():
    x = [[i * 10 * waiting.SCALE] for i in range(5)]
    model = dict(coordinates=x, wait=2)
    # The growing interpretation needs an eleventh write for a distance of ten.
    for sign, lag in ((0, 10), (-1, 11), (1, 10)):
        a, b = waiting.predictions(model, sign, np.array([500]))
        assert (a[0, 0, 1], b[0, 0, 1]) == (500 + lag, 502 + lag)
