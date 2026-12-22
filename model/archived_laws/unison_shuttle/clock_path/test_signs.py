"""Compare predicted probabilities to a full sign reader with separate link arithmetic."""

import json
import numpy as np
from ..hands import read as clocks
from . import read


def test_counts():
    data = json.loads((read.HERE / "signs.json").read_bytes())
    rows = [r for group in data["cases"].values() for r in group if r["horizon"]]
    assert len(rows) == 42
    for part, repeat, correct, clear in [
        ("all", "rounded", 37, 16),
        ("outside", "rounded_outside", 36, 12),
    ]:
        v = np.array([r[part]["ll"] for r in rows])
        assert (v > 0).sum() == correct and (v >= np.log(100)).sum() == clear
        assert min(v) > -np.log(100)
        np.testing.assert_allclose(
            v, [r[repeat]["ll"] for r in rows], rtol=0, atol=1e-6
        )


def test_new_signs():
    key = "shuttle/L2-243191/quiet"
    root = read.read.ROOT
    pin = json.loads((root / "manifest.json").read_bytes())["cases"][key]
    info, tape, hands, _ = read.records.receive(root, key, pin)
    rows = json.loads((read.read.HERE / "ambiguous.json").read_bytes())["quiet"][
        "cases"
    ][key]["rows"]
    item = next(
        q for q in rows if q["launch"]["write"] == 8 and q["launch"]["corner"] == 24
    )
    r = item["launch"]
    labels, p = read.targets(info, tape, r, item["horizon"])
    t, i = labels.T
    assert t.min() > 8
    # The full reader has the actual signed currents and uses Taylor drift.
    y, mask, moving = clocks.predict(
        info, tape["lab"], tape["lo"][:22] - tape["hi"][:22]
    )
    grid = np.zeros_like(mask, float)
    grid[mask] = y[:, 0]
    early = t < 22
    assert early.sum() > 100
    np.testing.assert_allclose(
        p[early, int(item["truth"] == "b")], grid[t[early], i[early]], atol=1e-9, rtol=0
    )
    # No measured electric level, release contrast or loop reading is needed.
    checks = {k: tape[k].copy() for k in ("lab", "lo", "hi")}
    checks["lo"][7] = np.nan
    checks["hi"][7] = np.nan
    after, retest = read.targets(info, checks, r, item["horizon"])
    np.testing.assert_array_equal(labels, after)
    np.testing.assert_allclose(p, retest, rtol=0, atol=1e-12)
    scores = read.measure(hands[t, i], p, item["truth"] == "b")
    assert 9.69 < scores["ll"] < 9.71
