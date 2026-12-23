"""Reconstruct the public releases, test the trap and verify the integer bounds."""
from . import panel_readout, retention, three_regions
from .screen import Screen


def test_reference_prefixes():
    assert panel_readout.check_release() == (2, 5)


def test_rotated_preparations():
    mesh = Screen(5)
    _, perm = three_regions.rotation(mesh)
    for region, labels in [(0, [12, 0, 0]), (1, [0, 0, 12])]:
        test = three_regions.observe(mesh, perm, 321, "hinge", region, steps=12)
        assert test["labels"] == labels
    # A detector reading a hard-coded location would fail this interchange.


def test_integer_certificate():
    retention.check()

def test_reference_source_contrasts():
    from fractions import Fraction
    import json
    from pathlib import Path

    runs = json.loads((Path(__file__).parent / "records/reference_20.json").read_text())["runs"]
    for seed, expected in [("321", 11333), ("881", -12460)]:
        lanes = [v for k, v in runs[seed]["sent"].items() if k.endswith(",0")]
        assert len(lanes) == 3
        m = {t: Fraction(sum(v[t-1] for v in lanes), 3**(t+1)) for t in range(5,9)}
        assert m[7] - m[6] == Fraction(expected, 2187)
