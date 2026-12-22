"""Check exact geometric certificates and the frozen chronological controls."""

from hashlib import sha256
import json

import numpy as np
import pytest

from . import audit_extension, extension, later
from .ranges import HERE
from .rays import DATES
from .waiting import SCALE


def test_exact_certificates():
    audit_extension.run()


def test_bounds():
    for name, x, g, h, table in extension.charts():
        lo, hi, _ = extension.bounds(table, g)
        assert h[591 - DATES[0]] == 195
        if name == "growing":
            at = hi[607 - DATES[0]]
            assert int(at[0] + at[2]) ** 2 < extension.norm2(x[2])
        else:
            at = 591 - DATES[0]
            assert [int(hi[at, 0]), int(hi[at, 2]), int(lo[at, 1])] == [
                SCALE,
                5 * SCALE,
                9 * SCALE,
            ]
            _, inv, L, H = extension.collapse(h, lo, hi)
            assert (L[inv] >= lo).all() and (H[inv] <= hi).all()


def test_changed_anchor_breaks_the_exclusion():
    _, x, g, h, b = next(extension.charts())
    lo, hi, _ = extension.bounds(b, g)
    ids, _, L, H = extension.collapse(h, lo, hi)
    extension.obstruction(x, ids, L, H, 195, 7, 1)
    x[1] *= 2
    with pytest.raises(AssertionError):
        extension.obstruction(x, ids, L, H, 195, 7, 1)


def test_early_late_and_censoring():
    t = np.array([10, 14, 16, 16])[:, None, None]
    labels = np.arange(9, 13)
    out = later.score(t, np.array([[2]]), np.array([[3]]), labels, 15)
    assert (out["early"], out["late"], out["excluded"]) == (1, 1, 2)
    assert out["max_early"] == out["max_late"] == 1
    assert out["missed_pairs"] == 1 and out["width"] == 2


def test_held_windows():
    for stem, plan, plane, space in [
        ("later", "LATER", 1669, 452),
        ("control", "CONTROL", 1752, 440),
    ]:
        data = json.loads((HERE / f"{stem}.json").read_bytes())
        assert (
            data["plan"] == sha256((HERE / f"{plan}_PLAN.md").read_bytes()).hexdigest()
        )
        assert data["fit"] == sha256((HERE / "extension.json").read_bytes()).hexdigest()
        assert data["complete"] == 400 * 91 * 5 and data["censored"] == 0
        assert data["different"] == 230 and data["max_spread"] == 3
        for key, expected in [("plane", plane), ("space", space)]:
            assert data[key]["early"] == expected and data[key]["late"] == 0
            assert data[key]["width"] == 8
        if stem == "later":
            assert "padded" not in data
        else:
            assert data["padded"]["missed_pairs"] == 0
            assert data["padded"]["width"] < 7
