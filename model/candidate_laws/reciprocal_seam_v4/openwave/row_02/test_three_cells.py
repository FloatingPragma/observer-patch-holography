"""Independent cell matrices, omitted phases and a separate delivery measurement."""

import json
from math import pi, sin, sqrt, hypot, atan, tan
from pathlib import Path
import numpy as np
import pytest
from ...runner import check
from . import three_cells as m

HERE = Path(m.__file__).parent
DATA = json.loads((HERE / "three_cells.json").read_bytes())


def test_independent_calibration():
    check(m.read(), DATA)
    gauge = json.loads((HERE.parent / "onset/gauge_route.json").read_bytes())
    assert gauge["manifest"] == DATA["manifest_sha256"]
    for n, intervals in enumerate(DATA["port_predictions"], 1):
        for (a, b), x in zip(
            intervals, gauge["registered"][f"B{n}"]["sharp"], strict=True
        ):
            assert a <= x <= b and b - a < 4e-7
    for name, v in (("exchange", pi / 4), ("absolute_chi", 1 / 108)):
        a, b = DATA["calibration"][name]
        assert a < v < b
    a, b = DATA["spatial_ratio"]
    assert 2.99999 < a < 3 < b < 3.00001


def test_bulk_formula_against_every_terminal():
    for r in [DATA["neutral"], *DATA["charged"]]:
        d = 0 if r["field"] is None else (6 * r["field"] + 9) / 108
        w = hypot(pi / 4, d / 2)
        p = (pi / 4 * sin(w) / w) ** 2
        theta = atan(d * tan(w) / (2 * w))
        c = sqrt(1 - p) * np.exp(1j * theta)
        t = 1j * sqrt(p)
        a = np.array([[c, t], [t, c.conjugate()]])
        for row in r["checks"]:
            z = -np.exp(1j * row["k"])
            u = np.array([[c, t / z], [t * z, c.conjugate()]]) @ a
            for v, report in zip(m.PROBES, row["terminal"], strict=True):
                x = u @ v
                np.testing.assert_allclose(
                    report,
                    [abs(x[1]) ** 2 / 3, abs(np.vdot(v, x)) ** 2 / 3, 1 / 3],
                    rtol=0,
                    atol=3e-14,
                )
            np.testing.assert_allclose(
                u + u.conj().T,
                2
                * (1 - 0.5 * p * (d / (pi / 4)) ** 2 - 2 * p * sin(row["k"] / 2) ** 2)
                * np.eye(2),
                atol=2e-14,
            )
            low, high = row["observed"]
            assert low < (np.trace(u).real / 2) ** 2 <= high
        assert abs(r["copied"][0] - r["copied"][1]) < 1e-14
        assert (
            abs(
                r["fringes"][0] - r["fringes"][1] - 4 * p * (1 - p) * sin(2 * theta) / 3
            )
            < 1e-14
        )
        # The other inverse-sine branch has the opposite cos(2 theta).
        assert (p - (1 - p) * np.cos(2 * theta)) ** 2 < r["checks"][0]["observed"][0]


def test_export_encloses_the_unrounded_phases_on_both_calibrations():
    for row in DATA["charged"]:
        for phases, name in (
            (row["fit"]["half_gap"], "nominal_half_gap"),
            (row["inertia_times_neutral_speed_squared"], "nominal_inertia_scale"),
        ):
            saved = row[name]
            for delta in (-2e-15, 0, 2e-15):
                endpoints = [p + delta for p in phases]
                assert m.units(endpoints) == saved
                lo, hi = [m.planck.ev(p, 2) for p in endpoints]
                assert saved["eV"][0] <= lo < hi <= saved["eV"][1]
                assert saved["kg"][0] <= m.planck.equivalent_kg(lo)
                assert saved["kg"][1] >= m.planck.equivalent_kg(hi)


def test_mass_interpretation_and_energy_origin():
    _, links = m.wiring(False)
    for r, margin in zip(DATA["charged"], (8.42e-7, 2.497e-5), strict=True):
        assert (
            r["fit"]["half_gap"][0] - r["inertia_times_neutral_speed_squared"][1]
            > margin
        )
        assert r["required_speed_squared"][0] > DATA["neutral"]["fit"]["p"][1]
        assert r["nominal_inertia_scale"]["eV"][0] > 1e26
        s, ix, _ = m.book(links, r["field"])
        s.electric += 0.57
        for probe in r["checks"]:
            for v, row in zip(m.PROBES, probe["terminal"], strict=True):
                np.testing.assert_allclose(
                    m.centre(s, ix, probe["k"], v), row, rtol=0, atol=2e-14
                )
    with pytest.raises(ValueError):
        m.decode(0, 0, 0)
    with pytest.raises(ValueError):
        m.decode(0.5, 0.6, 0.1)
