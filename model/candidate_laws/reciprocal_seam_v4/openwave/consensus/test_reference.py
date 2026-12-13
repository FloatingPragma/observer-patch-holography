"""Directly verify the price shifts on the measured complete preparations."""

import json
from pathlib import Path

from . import reference


def test_basis_and_calibrations():
    info = reference.read()
    assert info == json.loads(
        Path(reference.__file__).with_name("reference.json").read_bytes()
    )
    limits = info["independent_prices_missing"]
    assert [v["two_bodies"] for v in limits.values()] == [2, 1, 0]
    assert [v["positive_minus_neutral"] for v in limits.values()] == [1, 0, 0]
    assert info["rest_energy"] is None
    assert info["rest_energy_MeV"] is None
    for site, upper in [(1, 0), (0, 1), (-3, 7)]:
        n = 9 * site + upper
        p = 9 * site + 2 * upper
        assert n + site + upper == p + site
        shift = [site, site + upper, site, 2 * site + upper, upper]
        for change in [info["granted_turn"]] + [
            t["change"] for t in info["native_columns"]
        ]:
            assert sum(a * b for a, b in zip(change, shift, strict=True)) == 0
