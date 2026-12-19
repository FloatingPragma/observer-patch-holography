"""Boundary cases and offline checks of the delivered counts."""

from hashlib import sha256
import json

import pytest

from . import count


def test_equal_flat_halves():
    # Common event weight, inertial equal halves and exact volumes.
    for d in (3, 4):
        for x in (1, 19, 10**30):
            z = 2**d * x
            assert count.compatible(x, x, z, d)
            assert not count.compatible(x, x, z - 1, d)
    # d=4, 20% tolerance. 1.2 * 32 == 16 * 0.8 * 3.
    assert count.compatible(3, 3, 32, 4, 20)
    assert not count.compatible(3, 3, 32, 4, 19)
    with pytest.raises(ValueError):
        count.compatible(0, 1, 2, 4)


def test_stored_counts():
    saved = json.loads((count.HERE / "summary.json").read_bytes())
    assert saved["manifest"] == count.PIN
    assert saved["plan"] == sha256((count.HERE / "PLAN.md").read_bytes()).hexdigest()
    assert saved["receivers"] == [0, 1279]
    assert saved["budgets_percent"] == list(count.BUDGETS)
    rows = saved["rows"]
    assert (
        count.summarize(rows)
        == saved["violations"]
        == {
            "rings": {"4": [20, 20, 20], "3": [18, 5, 0]},
            "contacts": {"4": [20, 20, 19], "3": [0, 0, 0]},
            "versions": {"4": [20, 20, 20], "3": [20, 17, 6]},
        }
    )
    for rule in count.RULES:
        assert [(r["k"], r["home"]) for r in rows[rule]] == [
            (k, i) for k in count.GAPS for i in count.HOMES
        ]
        for r in rows[rule]:
            x, y, z = r["counts"]
            assert min(x, y) >= r["k"] - 1
            assert z >= x + y + 1
            assert 0 < r["peak"] < 1280
    assert max(r["peak"] for r in rows["rings"]) == 556
    assert rows["rings"][15]["counts"] == [300, 303, 2678]
    assert all(not count.compatible(*r["counts"], 4, 286, 1000) for r in rows["rings"])
    assert count.compatible(300, 303, 2678, 4, 287, 1000)
