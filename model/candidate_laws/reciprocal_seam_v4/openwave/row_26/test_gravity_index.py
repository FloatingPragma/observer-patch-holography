"""Catalogue coverage, corruption checks and independent geometric bounds."""

from fractions import Fraction as F
from io import BytesIO
import json

import numpy as np
import pytest

from . import gravity_index as g


def test_full_directory_coverage():
    root = g.OUT.parent / "gravity_dates"
    counts = g.read(root)
    assert counts["shape"]["count"] == 11_435_610
    assert counts["shape"]["neighbour_mass_length"] == 11_151_231
    assert counts["release"]["count"] == 164_592
    assert counts["release"]["neighbour_mass_length"] == 160_534
    assert counts["release"]["twice_radius_mass_length"] == 40_188
    meta = json.loads(g.OUT.read_bytes())
    assert {
        k: r["count"] for k, r in meta["groups"].items() if r["family"] == "contact"
    } == g.contacts.COUNTS
    assert len(meta["groups"]) == 135
    for row in meta["summary"].values():
        assert (
            row["count"]
            == row["home"]
            + row["unheard"]
            + row["last_only"]
            + row["twice_radius_compactness"]
        )
    r = g.read(root, key=("release/2", 18373))
    assert r["observer_zero_receipt"] == 3728 and r["excitation_rest_mass"] is None
    geom = r["if_static_vacuum_and_enrolled_neighbour_outside_rim"]
    assert F(".000097840") < F(geom["mass_length_upper"]) < F(".000097841")
    assert g.read(root, key=("shape/1", 1))["observer_zero_receipt"] == 9585
    assert g.read(root, key=("shape/104", 1))["observer_zero_receipt"] is None
    for key in (("shape/1", 0), ("unknown", 1), ("shape/1", 10469383)):
        with pytest.raises(ValueError):
            g.read(root, key=key)


def test_every_release_address_matches_its_measured_arrival():
    _, _, groups = g.clock.records()
    meta = json.loads(g.OUT.read_bytes())
    with (g.OUT.parent / "gravity_dates/release.bin").open("rb") as f:
        for key, rows in groups.items():
            d = rows[:, 5] // 16
            ticks = np.concatenate(list(g.read_group(f, meta["groups"][key])))
            np.testing.assert_array_equal(ticks, np.where(d < 0, g.MISS, d))
    assert sum(len(x) for x in groups.values()) == 164592


def test_blind_and_thin_cases():
    for d in (0, g.T, g.MISS):
        assert g.twice_radius(d) is None and g.clock.bound(d) is None
        assert g.report(d)["exclusion"]
    for d in (1, 2, 3, g.T // 2, g.T // 2 + 1, g.T - 1):
        h, limit = g.twice_radius(d)
        assert 0 < h < 1
        u = 1 + F(1, g.T - d)
        assert (1 - h / 2) / (1 - h) == u * u
        assert limit == (d * h / 4 if 2 * d <= g.T else None)
    assert g.clock.bound(4, 5) is None


def test_date_encoding():
    f = BytesIO()
    row = g.write_group(
        f, [np.array([9, 1, g.MISS, 0]), np.array([g.T, 7])], {"count": 6}
    )
    row.update(family="test")
    for entry, d in enumerate([9, 1, g.MISS, 0, g.T, 7], 1):
        f.seek(0)
        assert g.check_group(f, row, entry) == d
    f.seek(0)
    with pytest.raises(ValueError, match="corrupt"):
        g.check_group(f, dict(row, sha256="wrong"))
    with pytest.raises(ValueError, match="header"):
        g.check_group(BytesIO(bytes(8)), row)
