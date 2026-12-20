"""Check every spatial bin and reconstruct the diagnostic holdout writes."""

import json
from math import acos, ceil, cos, pi

import numpy as np
import pytest

from . import cone


def saved():
    return json.loads(cone.OUTPUT.read_text())


@pytest.mark.parametrize("phase", ["fit", "point", "fine"])
def test_geometry_and_independent_boundary_check(phase):
    info = next(cone.controls(phase))[1][0]
    layout = cone.geometry(info)
    edges, n = cone.chart.bearings(info)
    # Check inclusion by dot products in the lifted frame, avoiding arc
    # distances, ratios, the production padding and the contact-bin helper.
    z = np.sqrt(1 - 0.995**2)
    points = np.column_stack((0.995 * n, np.full(len(n), z)))
    dot = points @ points.T
    width = acos(dot[edges[:, 0], edges[:, 1]].min())
    assert width == pytest.approx(layout["advance"], rel=0, abs=1e-13)
    limit = ceil(pi / width)
    times = np.full_like(dot, limit + 1, dtype=int)
    for k in reversed(range(limit)):
        threshold = cos(k * width)
        diff = abs(dot - threshold)
        assert np.all((diff < 1e-13) | (diff > 1e-6))
        times[dot >= threshold - 1e-13] = k + 1
    a, b = edges.T
    vertices = np.minimum(times[a], times[b])
    actual = np.minimum(vertices[:, a], vertices[:, b])
    np.fill_diagonal(actual, 0)
    np.testing.assert_array_equal(vertices, layout["vertex"])
    np.testing.assert_array_equal(actual, layout["cone"])
    graph, report = cone.comparisons(info, layout)
    assert np.all(actual <= graph)
    for name in ("cone", "vertex", "original"):
        assert report[name] == saved()["layouts"][str(info["level"])][name]
    assert report["vertex"]["missing"] == 0


def test_rounding_and_counting():
    d = np.array([0, 0.5, 1, np.nextafter(1, 2), 1.00000001, 2])
    np.testing.assert_array_equal(cone.bins(d, 1), [1, 2, 2, 2, 3, 3])
    with pytest.raises(ValueError):
        cone.bins(d, 0)
    # At w=1,2,3 the extra uses are one pair, a pair and a gain,
    # then two gains that the other mask has not admitted yet.
    assert cone.counts(np.array([0, 1]), np.array([0, 3]), 3) == dict(
        earlier_sources=1, later_sources=0, allowed=15, extra=5, missing=0
    )


def test_all_archived_scores():
    groups = saved()["campaigns"]
    for phase, group in groups.items():
        book, data = (cone.original if phase == "fit" else cone.acquire).paths(phase)
        assert group["receipt"] == cone.packet.digest(book)
        assert group["data"] == cone.packet.digest(data)
        expected = {
            "fit": (140, 140, 140),
            "point": (33, 33, 33),
            "aperture": (216, 139, 139),
            "fine": (79, 79, 55),
            "holdout": (111, 104, 78),
        }[phase]
        total = np.zeros(3, int)
        for row in group["histories"]:
            if not row["writes"]:
                continue
            actual = np.array(row["recorded"])
            assert row["coverage"]["missing"] == 0
            forecasts = row["predictions"]
            assert forecasts["past"] == forecasts["cone"]
            for name, value in forecasts.items():
                assert (
                    cone.ordinary.scores(np.array(value), actual) == row["score"][name]
                )
            assert row["score"]["delayed"]["hits"] == 0
            total += [
                len(actual),
                row["score"]["cone"]["hits"],
                row["score"]["original"]["hits"],
            ]
        assert tuple(total) == expected


def test_fresh_ordinary_controls_with_no_incidence_distances(monkeypatch):
    def forbidden(*args):
        raise AssertionError("transport graph requested during prediction")

    monkeypatch.setattr(cone.chart, "maps", forbidden)
    rows = saved()["campaigns"]["holdout"]["histories"]
    for (opening, (info, t, _)), row in zip(cone.holdout.load(), rows, strict=True):
        assert opening == row["opening"]
        np.testing.assert_array_equal(t["close"][:, 60], row["recorded"])
        masks = cone.geometry(info)
        data = cone.inputs(info, {k: t[k] for k in ("lo", "hi", "lab")})
        short = data._replace(gains=data.gains[:3], local=data.local[:3])
        predicted = cone.reconstruct(short, masks)
        for name, values in predicted.items():
            np.testing.assert_allclose(
                values, row["predictions"][name][:3], atol=1e-10, rtol=0
            )
        assert abs(predicted["original"][1] - t["close"][1, 60]) > 0.002
        # Keep only the permitted first offers, gains and current local pair.
        bins = masks["cone"][:, 60]
        offers = data.opening.copy()
        offers[:, bins > 2] = np.nan
        gains = data.gains.astype(float)
        gains[np.arange(1, len(gains) + 1)[:, None] + bins > 2] = np.nan
        local = np.full_like(data.local, np.nan)
        local[1] = data.local[1]
        hidden = data._replace(opening=offers, gains=gains, local=local)
        assert abs(cone.ordinary.predict(hidden, bins, 2) - t["close"][1, 60]) < 1e-10
