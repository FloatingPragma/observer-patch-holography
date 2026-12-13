"""Independent exhaustive count-offset comparisons for the two witnesses."""

from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np
import pytest

from . import ranges_relax as fit


def inputs():
    panel = json.loads(fit.source.PANEL.read_bytes())
    arrivals = json.loads(fit.source.RECORD.read_bytes())["receipts"]
    return panel, arrivals


@pytest.mark.parametrize(("stations", "expected"), [(fit.PLANE, 2), (fit.SPACE, 1)])
def test_all_offsets(stations, expected):
    panel, rows = inputs()
    summary = fit.read()
    assert summary == json.loads(Path(fit.__file__).with_suffix(".json").read_bytes())
    h = panel["productive_ticks"] + [0, 0]
    required = sum(comb(k + 1, 2) for k in h)
    total = required
    added = 0
    # Enumerate every possible time difference. Weigh by the number
    # of covered pairs at that difference instead of testing endpoints.
    for i, j in combinations(range(9), 2):
        sq = sum((x - y) ** 2 for x, y in zip(stations[i], stations[j], strict=True))
        dt = np.arange(-h[i], h[j] + 1, dtype=np.int64)
        multiplicity = np.minimum(h[i], h[j] - dt) - np.maximum(0, -dt) + 1
        found = np.sign(dt) * ((1000 * dt) ** 2 >= sq)
        if j < 7:
            need = np.sign(dt) * (np.abs(dt) >= panel["direct_records"][i][j])
        elif i < 7:
            need = -(dt <= -rows[j - 7]["arrivals"][i]).astype(np.int64)
        else:
            need = np.zeros_like(dt)
        assert np.all((need == 0) | (found == need))
        total += int(multiplicity.sum())
        required += int(multiplicity[need != 0].sum())
        added += int(multiplicity[found != need].sum())
    assert total == summary["unordered_pairs"] == comb(sum(h) + len(h), 2)
    assert required == summary["actual_comparable_pairs"]
    assert added == expected


def test_lost_dependency():
    panel, rows = inputs()
    rows[1]["arrivals"][3] -= 2
    with pytest.raises(ValueError, match="lost dependency"):
        fit.cost(fit.SPACE, panel, rows)


def test_missing_comparison():
    panel, rows = inputs()
    panel["productive_ticks"][0] = 12000
    with pytest.raises(ValueError, match="interior B bracket"):
        fit.bound(panel, rows[0])
