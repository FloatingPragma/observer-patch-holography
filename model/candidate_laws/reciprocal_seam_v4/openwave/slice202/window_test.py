"""Direct enumeration of the seven-record relay bounds."""

from decimal import Decimal
from itertools import combinations
import json
import pytest
from . import window as w


def test_receipts_and_brackets(monkeypatch):
    result = w.read()
    assert result == json.loads(w.OUT.read_bytes())
    clock = w.load("../row_27/common_time.json")
    d, h = clock["thresholds"], clock["last_entry"]
    valid = [
        t
        for t in range(min(h) + 1)
        if all(
            0 <= t - r and t + r <= end
            for end, row in zip(h, d, strict=True)
            for r in row
        )
    ]
    assert valid == list(range(3729, 6511))
    assert result["common"]["intervals"] == len(valid) - 1
    assert Decimal(result["observer_zero"]["seconds"]) == Decimal("7.5218678144e-40")
    assert result["clock_test"]["intervals"] > max(h)
    monkeypatch.setitem(w.PINS, "ranges.json", "0" * 64)
    with pytest.raises(ValueError):
        w.read()


def test_all_subsets_and_tight_control():
    panel = w.load("ranges.json")
    d, h = panel["direct_records"], panel["productive_ticks"]
    for c in range(7):
        for size in range(1, 7):
            for peers in combinations([i for i in range(7) if i != c], size):
                start = count = 0
                while True:
                    arrivals = [(i, start + d[c][i]) for i in peers]
                    end = max(t + d[i][c] for i, t in arrivals)
                    if end > h[c] or any(t > h[i] for i, t in arrivals):
                        break
                    start = end
                    count += 1
                assert count == w.capacity(d, h, c, peers)[2]
    data = w.read()
    assert data["subset_counts"] == {"1": 56, "6976": 7}
    assert data["largest_repeatable"] == [panel["offsets"][:4]]
    peers = range(1, 7)
    assert w.capacity(d, h, 0, peers) == (7458, 6494, 1)
    longer = [u + v for u, v in zip(h, data["all_peers"]["extra_for_two"], strict=True)]
    assert w.capacity(d, longer, 0, peers)[2] == 2
    for j in (0, 4, 5, 6):
        shorter = longer.copy()
        shorter[j] -= 1
        assert w.capacity(d, shorter, 0, peers)[2] == 1


def test_common_halo_lower_bound():
    panel = w.load("ranges.json")
    d, h = panel["direct_records"], panel["productive_ticks"]
    needed = 4 * max(d[0])
    minimum = [needed - r for r in d[0]]
    assert [u - v for u, v in zip(minimum, h, strict=True)] == [
        964,
        964,
        964,
        964,
        950,
        952,
        948,
    ]
    for i, j in combinations(range(7), 2):
        assert abs(minimum[i] - minimum[j]) <= d[i][j]
        assert abs(h[i] - h[j]) <= d[i][j]
    assert w.capacity(d, minimum, 0, range(1, 7))[2] == 2
