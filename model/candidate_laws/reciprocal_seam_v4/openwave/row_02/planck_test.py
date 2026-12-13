"""SI calibration uses radians per sweep and counts every continuing record."""

import json
from math import tau
from pathlib import Path

import pytest

from . import planck as p

ROOT = Path(__file__).parent


def test_phase_units():
    assert p.ev(tau, 6, tick_seconds=1 / 6) == pytest.approx(
        6.62607015e-34 / 1.602176634e-19, rel=1e-14, abs=0
    )
    assert p.ev(1, 6) == pytest.approx(2.03481667275e27, rel=1e-10)
    assert p.equivalent_kg(1.0) == pytest.approx(1.7826619216e-36, rel=1e-9, abs=0)
    assert 2.51e-22 < 511000 / p.ev(1, 6) < 2.52e-22
    assert p.ev(2, 6) == p.ev(1, 3)
    with pytest.raises(ValueError):
        p.ev(1, 0)


def test_planck_assignment():
    data = json.loads((ROOT / "slow_release.json").read_bytes())
    for k, band in (("-1", (1.306e26, 1.307e26)), ("0", (3.872e26, 3.873e26))):
        a, b = data["panels"][k]["effective_rest"]
        assert band[0] < p.ev(a, 6) < p.ev(b, 6) < band[1]
        assert p.ev(a, 6) > 511000 * 1e20
