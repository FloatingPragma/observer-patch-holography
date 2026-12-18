"""Check the chart-free force test against direct readings and feasible witnesses."""

import json

import numpy as np
import pytest

from ..chime import sphere
from ..unison.round_screen import geometry
from . import restoring as reader


@pytest.mark.parametrize("level", range(5))
def test_direction_family_contains_installed_comparison(level):
    faces = sphere.sphere(level)
    basis = reader.classes(faces)
    np.testing.assert_allclose(basis.T @ basis, np.eye(basis.shape[1]), atol=1e-13)
    # Independent check on the supplied chart. The estimates never use this vector.
    installed = np.sqrt(geometry.chart(faces).area)
    np.testing.assert_allclose(basis @ (basis.T @ installed), installed, atol=1e-12)
    assert installed.std() / installed.mean() < .069


def test_dense_sine_comparison_without_round_geometry(monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("the blind reader cannot call the chart")
    monkeypatch.setattr(geometry, "chart", forbidden)
    faces, tape, _ = reader.weave(1, 7302)
    bundle = tape["rate"]
    y, x, lam, indices, mean = reader.contrasts(faces, bundle)
    count = len(bundle)
    sine = np.sqrt(2/count)*np.sin((np.pi/count)*np.outer(indices, indices))
    diff = np.eye(count)[:-1] - np.eye(count)[1:]
    np.testing.assert_allclose(sine @ diff @ diff.T @ sine.T, np.diag(lam), atol=1e-12)
    u = np.ones(bundle.shape[1]) / np.sqrt(bundle.shape[1])
    np.testing.assert_allclose(y @ mean, sine @ diff @ bundle[:, :, 1] @ u, atol=1e-12)
    measured = (bundle[:-1, :, 2] + bundle[1:, :, 0]) / 2
    np.testing.assert_allclose(x @ mean, sine @ measured @ u, atol=1e-12)
    altered = bundle.copy()
    altered[0, 0, 3] = 2.
    with pytest.raises(ValueError, match="unlaunched"):
        reader.contrasts(faces, altered)


def test_tangent_never_excludes_an_interior_witness():
    rng = np.random.default_rng(12871)
    for _ in range(60):
        mean = np.array([.6, .8])
        v = mean + rng.normal(size=2)*.1
        v /= np.linalg.norm(v)
        assert abs(v @ mean) > np.sqrt(.5)
        mat = rng.normal(size=(8, 2))*50.
        error = rng.normal(size=8)
        mat += np.outer(error - mat @ v, v)
        shift = rng.normal(size=(8, 2))*100.
        t = rng.uniform()
        for direction in (None, mean):
            assert not reader.excludes(mat-t*shift, mat+(1-t)*shift, np.ones(8),
                                       error@error + .1, np.max(error**2) + .1, direction)
    # An unconstrained null direction outside the declared spread.
    rows = 100.*np.array([[.6, .8], [.6, .8]])
    assert not reader.excludes(rows, rows, np.ones(2), 10., 9.)
    assert reader.excludes(rows, rows, np.ones(2), 10., 9., mean)


def test_unbounded_search_keeps_positive_zero_and_reversed_examples():
    x = np.eye(2)*500.
    for gain in (-77., -1., -.04, 0., 1., 12.):
        result = reader.invert(x*gain, x, np.ones(2), 1., .01)
        assert any((lo is None or lo <= gain) and (hi is None or gain <= hi)
                   for lo, hi in result)
        if gain:
            assert all((lo is not None and lo > 0) or (hi is not None and hi < 0)
                       for lo, hi in result)


def test_replay_weave_intervals_and_keep_short_histories():
    data = json.loads((reader.HERE / "restoring.json").read_bytes())
    # Rebuild the primary comparison from all four L2 settlements.
    rows = []
    for level, seed in reader.BOOKINGS:
        if level == 2:
            faces, tape, info = reader.weave(level, seed)
            rows.append(dict(info=info, stats=reader.pin.statistics(tape),
                             contrasts=reader.contrasts(faces, tape["rate"])))
    stored = data["weave"][1]
    assert [r["info"] for r in rows] == stored["sources"]
    result = reader.compare(rows, reader.RISK)
    for family in ("free", "spread"):
        assert json.loads(json.dumps(result[family])) == stored["full"][family]
    for law in ("weave", "arc"):
        for group in data[law]:
            assert len(group["sources"]) == 4
            if group["level"] < 2:
                continue
            full = group["full"]
            reference = np.sqrt(1.5)/(6*geometry.chart(sphere.sphere(group["level"])).radius)
            for family in ("free", "spread"):
                limits = full[family]["joint"]
                assert all((lo is not None and lo > 0) or (hi is not None and hi < 0)
                           for lo, hi in limits)
                assert any(lo is not None and hi is not None and lo < reference < hi
                           for lo, hi in limits)
            (interval,) = full["spread"]["joint"]
            assert 0 < interval[0] < interval[1]


def test_arc_clock_ratio_with_free_restoring_gain():
    data = json.loads((reader.HERE / "restoring.json").read_bytes())
    path = reader.HERE.parent / "unison" / "round_screen" / "spectra" / "identification"
    width = json.loads((path / "width.json").read_bytes())
    assert width["release"] == data["spectra"] and width["unforced"] == data["unforced"]
    assert 15*data["risk"] + 144*width["risk"] < .036
    by_name = {r["run"]: r for r in width["runs"]}
    level_four = []
    for group in data["arc"][2:]:
        bounds = group["full"]
        (drift,) = bounds["drift"]
        (kick,) = bounds["spread"]["joint"]
        scale = np.sqrt(drift[0]*kick[0])
        for info in group["sources"]:
            row = by_name[info["run"]]
            assert all(row[name] == value for name, value in info.items())
            ratios = [row[key]["limit"]/scale for key in ("free_width", "odd_free")]
            if group["level"] < 4:
                assert min(ratios) > 2
            else:
                level_four.append(ratios)
    np.testing.assert_array_equal(np.ceil(1000*np.array(level_four)),
                                  [[1929, 1891], [1814, 1858], [1777, 2058], [1885, 1841]])
