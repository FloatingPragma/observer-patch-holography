"""Check the public join, the raw detector predictions, and the crossing control."""

from collections import Counter
import csv
from math import atan2

import pytest

from . import mass_table as table


def test_export_and_keys():
    assert table.OUT.read_bytes() == table.render().encode("utf-8")
    with table.OUT.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    guides = {
        (s["group"], s["entry"]): s for s in table.load("spatial_inputs")["sources"]
    }
    assert len(guides) == 9 and len({g for g, _ in guides}) == 6
    keys = [(int(r["group"]), int(r["entry"]), int(r["f"]), r["pattern"]) for r in rows]
    assert keys == sorted(
        (*k, f, p)
        for k in guides
        for f in range(-3, 1)
        for p in ("uniform", "balanced", "insert")
    )
    for (group, entry, f, pattern), row in zip(keys, rows, strict=True):
        src = guides[group, entry]
        assert [int(row[f"holder_{i}"]) for i in range(8)] == src["path"][-8:]
        expected = next(
            q for q in src["settings"] if q["f"] == f and q["pattern"] == pattern
        )
        assert [int(row[f"field_{i}"]) for i in range(7)] == expected["wire"][
            "segment_fields"
        ][-7:]
        assert row["mass_eV"] == row["mass_kg"] == ""
        assert row["writes_per_sweep"] == "2"
    duplicate = {"group": 2, "entry": 1235, "key": "uniform_-1"}
    with pytest.raises(ValueError, match="duplicate"):
        table.index([duplicate, duplicate])


def test_ports_and_cut():
    rows = table.rows()
    assert Counter(r["reading_class"] for r in rows) == dict(
        split_two=36, crossing_four=36, split_six=36
    )
    for r in rows:
        n = r["period_seats"]
        a, b, c, d = (r[f"port_{q}"] for q in "abcd")
        beat = abs(atan2(c - d, a - b))
        assert abs(beat - 2 * r["half_split_rad_per_sweep"]) < 1e-12
        assert (
            abs(beat - r["forecast_rad_per_sweep"])
            <= r["port_tolerance"] + r["forecast_tolerance"]
        )
        assert (r["cut_left"], r["cut_right"]) == (
            r[f"holder_{n}"],
            r[f"holder_{n + 1}"],
        )
        for key in ("mode1", "mode2", "control"):
            w, p0, p1, current = (
                r[f"{key}_{k}"] for k in ("weight", "before", "after", "current")
            )
            assert 0 < w <= 1 + 1e-12 and 0 <= p0 <= 1 and 0 <= p1 <= 1
            assert abs(w * (p1 - p0) - current) < 1e-12
        assert r["control_current"] > 0.23
        first, second = r["mode1_current"], r["mode2_current"]
        if n == 4:
            assert r["mode_basis"] == "current" and beat < r["port_tolerance"]
            assert first < -0.351 and second > 0.351 and abs(first + second) < 1e-12
        else:
            assert r["mode_basis"] == "sweep" and beat > 0.016
            assert max(abs(first), abs(second)) < 1e-12
        assert r["return_holder"] == r["holder_4"]
        assert r["end_orientation"] == (-1 if n == 4 else 1)
        assert r["activation_error"] == (1.5e-6 if n == 4 else 2e-7)
        assert (
            abs(r["activation_01_rad_per_write"] - r["activation_12_rad_per_write"])
            < 1e-12
        )
        assert abs(r["isolated_return_4"] - r["left_return_3"]) < 1e-12
        assert (r["activation_01_rad_per_write"] > 0) == (r["f"] >= -1)
        assert abs(r["activation_12_rad_per_write"]) > 0.0137
        assert abs(r["return_forecast_rad_per_sweep"] - beat) < 1e-12
        if n == 2:
            assert abs(2 * r["return_half_gap"] - beat) < 1e-12
            assert (
                r["spatial_inertia_lo"]
                < r["return_inverse_curvature"]
                < r["spatial_inertia_hi"]
            )
            assert r["spatial_half_gap_lo"] < beat / 2 < r["spatial_half_gap_hi"]
            assert r["spatial_kappa_lo"] > 0
        else:
            assert r["return_half_gap"] == r["return_inverse_curvature"] == ""
            assert all(v == "" for k, v in r.items() if k.startswith("spatial_"))
