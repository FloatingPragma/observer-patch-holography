"""No Collider checkout needed. Test the indexed observations, not an inferred mass."""

from fractions import Fraction
import pytest

from . import catalogue_shape as m


def test_local_pins_and_scope():
    d = m.read("catalogue_shape")
    assert m.check(d) == d["audit"]
    s, r = d["sources"], d["audit"]
    assert (s["footprint_classes"], s["footprints"], s["singles"]) == (
        104,
        11435610,
        10469382,
    )
    assert s["by_repairs"]["2"] == 912518
    assert sum(s["by_repairs"].values()) - 912518 == 139530
    assert s["six_home_topologies"] == {"2": 73378, "3": 42628, "4": 3162}
    assert r["missing_colour_inventory"] == 119168
    assert r["six_home_path_flags"] == {"0000": 663, "1111": 2696}
    assert r["three_home_issuers"] == 164592 and r["settings"] == 12
    assert r["matched_gravitational_masses"] == 0 and r["gravitational_mass"] is None


def test_both_transfers_and_changed_pin():
    d = m.read("catalogue_shape")
    arm = d["audit"]["control"]
    assert arm["level"] == 4 and arm["holders"] == [288, 291, 290, 481, 483, 480]
    assert (
        Fraction(arm["dual_volume_squared"]) == Fraction(16, 9) * Fraction(17, 8) ** 3
    )
    for h, t in zip(
        (Fraction(127, 128), Fraction(1), Fraction(128, 127)),
        arm["transfers"],
        strict=True,
    ):
        assert Fraction(t) == Fraction(12, 17) * (h - h**-2)
    d["sources"]["manifest_sha256"] = "0" * 64
    with pytest.raises(AssertionError):
        m.check(d)
