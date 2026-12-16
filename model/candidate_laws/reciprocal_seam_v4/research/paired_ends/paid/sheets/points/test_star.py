"""Infer both coefficients on the four-holder laws with independently varied inputs."""

import json

import numpy as np
import pytest

from ...read import Unresolved, intersects
from . import star


@pytest.mark.parametrize("g,chi", ((.78, -.019), (.793, .022), (.788, 0.), (.781, .008)))
def test_unfixed_exchange_on_full_sector(monkeypatch, g, chi):
    native = star.native
    actual = native.Sector._generator

    def changed(sector, layer):
        electric = np.diag(sector.electric)
        return (actual(sector, layer)-electric)*(g/native.G)+108*chi*electric

    monkeypatch.setattr(native.Sector, "_generator", changed)
    names, _ = native.registration()
    rates = native.raw(names, 5, 0)
    # Perturb every early reading, including the first common occupation.
    unit = star.infer(rates[:, :2]+.98*star.EPS*np.array([
        [1, -1], [-1, 1], [1, 1], [-1, -1]]))
    assert intersects(unit["exchange"], [g]*2)
    assert intersects(unit["chi"], [chi]*2)
    assert np.ptp(unit["exchange"]) < 3e-7
    assert np.ptp(unit["chi"]) < 3e-8
    for odd, data in enumerate(native.READER[::2] @ rates):
        direct = star.predict(g, chi, 5, 0, odd)
        np.testing.assert_allclose(direct, data, atol=1e-12, rtol=0)


def test_late_comparisons_and_surcharge():
    result = star.report()
    assert all(result["agreement"].values())
    for name, trial in result["held"].items():
        assert trial["allowance"] < .000051
        for sector in trial["checks"]:
            assert sector["misses"] == (21 if name == "extra" else 0)
            if name == "extra":
                assert sector["maximum"] > .15
    saved = json.loads(star.native.OUT.read_bytes())
    original = np.array(saved["cases"]["lower"]["conditional"])
    names, _ = star.native.registration()
    changed = star.native.raw(names, 5, 0, extra=1/27)
    np.testing.assert_allclose(original, changed, atol=1e-12, rtol=0)
    with pytest.raises(ValueError):
        star.infer(original)
    with pytest.raises(Unresolved):
        star.infer(.4*original[:, :2]+.3)
    broken = original[:, :2].copy()
    broken[1, 0] += .001
    with pytest.raises(Unresolved):
        star.infer(broken)
