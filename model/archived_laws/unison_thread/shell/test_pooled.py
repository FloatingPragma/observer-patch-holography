"""Check scores against the earlier held prediction and the original shell reader."""

import json
import numpy as np
import pytest
from ..compass import archive
from ..passage import read, settle
from ..radial import project
from . import depth, pooled


def test_pools_and_frozen_prediction():
    computed = pooled.report()
    saved = json.loads((pooled.HERE / "pooled.json").read_bytes())
    old = json.loads((archive.HERE / "results.json").read_bytes())["panels"]
    assert computed["archives"] == saved["archives"]
    for name, n in (("fresh", 554), ("combined", 898)):
        panels = [
            v
            for k, v in computed["panels"].items()
            if name == "combined" or k.startswith("157")
        ]
        assert n == computed[name]["n"] == sum(p["n"] for p in panels)
        for case in pooled.CASES:
            row, ref = computed[name][case], saved[name][case]
            for field in ("at_084", "at_0871"):
                assert row[field] == pytest.approx(
                    sum(p[case][field] for p in panels), abs=1e-9
                )
                assert row[field] == pytest.approx(ref[field], abs=1e-8)
            assert row["possible"] == ref["possible"]
            assert row["inside"] == ref["inside"]
            if name == "combined":
                assert row["possible"] == []
                assert (
                    pooled.LIMIT
                    < row["global_lower"]
                    <= row["minimum_upper"]
                    < row["global_lower"] + 0.02
                )
            else:
                assert any(a < 0.84 < b for a, b in row["inside"])
                assert row["at_084"] < pooled.LIMIT < row["at_0871"]
    for level, panel in old.items():
        x = computed["panels"]["157" + level]
        for case, previous in (
            ("meter_vs_meter", "total"),
            ("unit_vs_unit", "unit_total"),
        ):
            assert x[case]["at_0871"] == pytest.approx(
                panel["primary"]["fixed"][previous], abs=1e-8
            )


@pytest.mark.parametrize("key", ["L2-1572001", "L3-1573001"])
def test_independent_likelihood_and_intervals(key):
    info, tape, y = settle.read(key, archive.ROOT, archive.BOOK)
    test = pooled.measure(
        [key],
        archive.ROOT,
        archive.BOOK,
        project.frame(info, check=True),
        (info["faces"], info["neighbors"]),
    )
    rows = read.select(info, tape["lab"])
    h, _ = depth.predict(info, tape, rows, project.frame(info))
    signs = np.array([y[r["t"] - 1, r["j"]] for r in rows])
    left = np.array([0.0, 0.0, 0.16, 0.819, 0.84, 0.871, 0.9999])
    right = np.array([1e-10, 0.17, 0.65, 0.84, 0.84, 0.871, 1.0])
    for case in pooled.CASES:
        a, b = case.split("_vs_")
        ref = depth.Comparison(h, signs, unit=(a == "unit"))
        alt = depth.Comparison(h, signs, unit=(b == "unit"))
        lo, hi = test.bounds(left, right, case)
        for s in np.linspace(0.0, 1.0, 25):
            raw = alt.score(left + s * (right - left)) + ref.numerator - alt.numerator
            assert np.all((lo - 1e-8 <= raw) & (raw <= hi + 1e-8))
        np.testing.assert_allclose(lo[4:6], hi[4:6], rtol=0, atol=1e-10)
