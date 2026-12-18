"""The split components must recover the existing conditional transfer."""
import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen import (
    bands, geometry, latitude, receive, response, series,
)
from model.candidate_laws.unison.round_screen.spectra import lines


def _data():
    return json.loads(Path(response.__file__).with_suffix(".json").read_text())["series"]


def test_conditional_components_from_received_series():
    log, tape, _ = receive.load("series")
    rows = lines.measure(log, tape, series.OFFSET)
    assert len(rows) == 24 and all(r["valid"] for r in rows)
    assert len({(r["degree"], r["ell"]) for r in rows}) == 15
    json.dumps(rows, allow_nan=False)
    delta = bands.H * bands.SPEED / geometry.chart(log["faces"]).radius
    reference = _data()
    for key, suffix in (("forward", ""), ("reverse", "_swap")):
        depth = np.zeros(3)
        for (n, ell), line_a, line_b in zip(
            latitude.LINES, reference[key]["square"], reference[key]["fourth"]
        ):
            for degree, expected in ((n, line_a), (n + 1, line_b)):
                if degree > 4:
                    continue
                subset = [r for r in rows if (r["degree"], r["ell"]) == (degree, ell)]
                assert all(r["parity"] == ("even" if degree == n else "odd") for r in subset)
                weight = sum(r["weight" + suffix] for r in subset)
                assert weight == pytest.approx(expected, rel=1e-6)
                for r in subset:
                    v = r["weight" + suffix] * np.exp(-r["omega" + suffix] / delta)
                    depth += v * np.asarray([
                        latitude._radial(degree, ell, a) * latitude._radial(degree, ell, b)
                        for a, b in latitude.VIEWS
                    ])
        np.testing.assert_allclose(depth, reference[key]["depth"], rtol=1e-6)


def test_unequal_constituents_and_clock():
    data = _data()
    data["rate"][1]["energy"] = 1.7
    data["rate"][1]["power"] = 0.35
    def choose(step):
        rows = lines.read(data, step, ages=100)
        return next(r for r in rows if r["modes"] == [1, 1] and r["ell"] == 0)
    r = choose(0.062)
    assert r["omega"] == pytest.approx(0.062 * 3.4)
    assert r["weight"] == pytest.approx(0.35**2 / 3)
    assert r["omega_swap"] == pytest.approx(0.062 * 2 * data["close"][1]["energy"])
    assert r["flags"] == ["detector_energy", "detector_power"]
    assert choose(0.031)["omega"] == pytest.approx(r["omega"] / 2)


def test_failed_readings():
    data = _data()
    data["rate"][2]["late"] = 0.9
    rows = lines.read(data, 0.061, ages=99)
    assert all(r["valid"] == (2 not in r["modes"]) for r in rows)
    with pytest.raises(ValueError, match="no held"):
        lines.read(data, 0.061, ages=64)
    assert all("short_holdout" in r["flags"] for r in lines.read(data, 0.061, ages=65))
    assert all(not r["valid"] for r in lines.read(data, 0.061))
    assert any("sum_above_nyquist" in r["flags"] for r in lines.read(data, 0.7, ages=99))
    data["close"][0]["power"] = float("nan")
    with pytest.raises(ValueError, match="nonfinite"):
        lines.read(data, 0.061, ages=99)


def test_node_is_kept_for_audit_and_omitted_in_view():
    from model.candidate_laws.unison.round_screen.spectra import catalogue
    rows = [catalogue.physical(r) for r in lines.read(_data(), .061, ages=99)]
    nodes = [r for r in rows if r["node"]]
    assert len(nodes) == 1
    assert (nodes[0]["weight"] > 0 and nodes[0]["bulk_weight"] == 0
            and nodes[0]["valid"] and nodes[0]["modes"] == [1, 1])
    assert abs(latitude._radial(2, 0, catalogue.LATITUDE)) < 1e-14
    groups = catalogue.families(rows)
    assert [g["components"] for g in groups] == [1, 2, 3, 6, 11]
    assert all(g["complete"] for g in groups)
    assert not catalogue.families(rows[:-1])[-1]["complete"]
