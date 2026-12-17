"""Independent checks of the complete-component positions and their readings."""

import csv
from itertools import pairwise

import networkx as nx
import numpy as np
import pytest
from scipy.spatial.distance import pdist

from . import network, separation, survey
from .registration import GUIDE, HERE
from .test_motion import same, saved


def charts():
    with (HERE / "sites.csv").open() as stream:
        table = list(csv.reader(stream))[1:]
    for level in range(1, 5):
        rows = [r for r in table if int(r[0]) == level]
        names = np.array([int(r[1]) for r in rows])
        a = np.array([r[2:5] for r in rows], float)
        b = np.array([r[5:8] for r in rows], float)
        grid = np.array([r[8:] for r in rows], np.int64)
        yield names, a, b, grid


def test_all_positions_and_integer_bounds():
    records = network.read()
    result = saved("network")
    same(network.colour_bank(), result["colour"])
    cal = network.calibration(records["hand"], result["colour"])
    np.testing.assert_allclose(cal[-1], result["rotation"], atol=1e-12, rtol=0)
    np.testing.assert_allclose(cal[-1].T @ cal[-1], np.eye(3), atol=1e-12, rtol=0)
    assert set(result["field_axes"]).isdisjoint(result["relay_axes"])
    for row, target, (sites, a, b, grid) in zip(
        records["levels"], result["levels"], charts(), strict=True
    ):
        pairs = network.archive(row)
        decoded, names, x, y, _ = network.stats(row, cal, pairs)
        np.testing.assert_array_equal(names, sites)
        np.testing.assert_allclose(a, x, atol=1e-10, rtol=0)
        np.testing.assert_allclose(b, y, atol=1e-10, rtol=0)
        _, ends, inc, c = network.incidence(row)
        g = nx.Graph()
        g.add_edges_from(ends)
        dist = nx.single_source_shortest_path_length(g, 0)
        assert [dist[i] for i in range(len(names))] == [
            row["home_at_0"][k] for k in sites
        ]
        assert list(names[:4]) == [0, 1, 2, 3]
        assert (c.T @ inc).nnz == 0
        certificate = separation.certify(row, inc, grid, cal[1], pairs)
        assert target["certificate"] == certificate
        assert np.sqrt(certificate["radius_in_contacts"] * len(ends)) < 804
        s = np.linalg.svd(grid[1:4] / certificate["scale"], compute_uv=False)[-1]
        assert (
            s - 3 * certificate["coordinate_error_units"] / certificate["scale"]
            > 0.0038
        )
        # Numerical proposals can round differently on another BLAS.
        # Both the saved and fresh proposals must prove the following.
        for check in (certificate, decoded["certificate"]):
            scale = check["scale"]
            assert check["coordinate_error_units"] < 2e-7 * scale
            assert check["least_separation_units"] > 0.0047 * scale
            assert check["absolute_determinant_lower_units_cubed"] > 0.002 * scale**3
        decoded["certificate"] = certificate
        same(decoded, target)
        assert decoded["frame_error"] < 2e-11
        assert decoded["frame_difference_from_four_sites"] < 2e-10
        assert decoded["test"]["max_velocity_error"] < 1e-11
        assert decoded["test"]["max_electric_position_error"] < 1e-11
        assert decoded["test"]["raw_disagreement"] > 0.85
        assert all(a["raw_drift_after_arrival"] > 0.06 for a in decoded["test"]["arms"])


def test_orientation_and_missing_face_report_controls():
    data = network.read()
    row = data["levels"][0]
    pairs = network.archive(row)
    cal = network.calibration(data["hand"], network.colour_bank())
    sites, ends, b, c = network.incidence(row)
    raw = network.reports(cal[0], pairs)
    v = network.field_survey(sites, ends, c, raw)[0]
    # Change the link orientation and all three signed quantities together.
    x = network.field_survey(sites, ends[:, ::-1], -c, -raw)[0]
    np.testing.assert_allclose(x, v, atol=1e-11, rtol=0)
    # Splitting a comparison over two visits would spuriously double
    # its weight in the mean. A reweighted relay gives a different prediction.
    z = network.relay_survey(
        len(sites), np.vstack([ends, ends]), np.vstack([raw, raw]), 0
    )
    np.testing.assert_allclose(z, v, atol=1e-11, rtol=0)
    m = np.argmax(abs(raw - b @ v).sum(axis=1))
    z = network.relay_survey(
        len(sites), np.vstack([ends, ends[m]]), np.vstack([raw, raw[m]]), 0
    )
    assert abs(z - v).max() > 0.1
    # Missing a circulation cannot be silently treated as a bridge.
    assert len(row["responses"][m]) == 6
    del row["responses"][m][4:]
    with pytest.raises(ValueError, match="closed currents"):
        network.incidence(row)


def test_free_field_and_moving_charge_replayed_from_difference_only():
    # Direct recurrence from zero on the difference of the two arms.
    # The Collider instead evolves two fully balanced fields independently.
    for row in network.read()["levels"]:
        names, _, b, c = network.incidence(row)
        for arm in row["transfer"]["arms"]:
            steps = arm["path"]
            sampled = {r["local_write"]: r for r in arm["readings"]}
            assert sorted(sampled) == [
                *range(len(steps)),
                len(steps),
                len(steps) + 4,
                len(steps) + 16,
            ]
            e = np.zeros(b.shape[0])
            f = np.zeros(c.shape[1])
            for t in range(1, max(sampled) + 1):
                if t < len(steps):
                    i, j = np.searchsorted(names, steps[t - 1 : t + 1])
                    signs = (b[:, i] - b[:, j]).toarray().ravel()
                    (k,) = np.flatnonzero(abs(signs) == 2)
                    e[k] += signs[k] / 2
                f -= 2 * (c.T @ e) / row["corners"]
                e += c @ f / 3
                if t in sampled:
                    np.testing.assert_allclose(
                        e, sampled[t]["electric"], atol=2e-12, rtol=0
                    )
                    assert sampled[t]["presence"] == steps[min(t, len(steps) - 1)]


def test_free_and_occupied_guides_agree_with_field_calibration():
    _, level2, level3, level4 = list(charts())

    def selected(level, ids):
        names, a, _, _ = level
        return a[np.searchsorted(names, ids)]

    x = selected(level2, GUIDE)
    first = survey.recover(survey.read(), 152)[0]
    np.testing.assert_allclose(pdist(x), pdist(first), atol=1e-10, rtol=0)

    # The exact triangle predictions of the five-occupied-holder guide.
    def area2(a, b, c):
        return np.linalg.norm(np.cross(b - a, c - a)) ** 2 / 4

    a = (1 + 1 / np.sqrt(5)) / 2
    np.testing.assert_allclose(
        [area2(*x[i : i + 3]) for i in range(3)],
        [1 / 20, 3 * a * a / 16, a / 4],
        atol=1e-10,
        rtol=0,
    )
    j = saved("junction")
    z = selected(level3, j["registration"]["sites"])
    d = z[1:] - z[0]
    np.testing.assert_allclose(d @ d.T, j["analysis"]["gram"], atol=1e-10, rtol=0)
    for origin, trial in saved("tracks")["runs"].items():
        trail = trial["first_far"]["addresses"]
        assert int(origin) == trail[0]
        u = selected(level2, trail)
        for k, (i, j) in enumerate(pairwise(trail)):
            assert (
                abs(
                    np.linalg.norm(u[k + 1] - u[k])
                    - np.linalg.norm(first[GUIDE.index(j)] - first[GUIDE.index(i)])
                )
                < 1e-10
            )
    gravity = selected(level4, [291, 290, 481, 483, 480, 288, 482])
    for i in range(2):
        assert abs(area2(*gravity[i : i + 3]) - 1 / 5) < 1e-10
    assert np.linalg.matrix_rank(gravity - gravity[0], tol=1e-9) == 2


def test_integer_certificate_rejects_collapsed_map():
    row = network.read()["levels"][0]
    _, _, b, _ = network.incidence(row)
    bank = network.calibration(network.read()["hand"], network.colour_bank())[1]
    grid = np.zeros((b.shape[1], 3), dtype=np.int64)
    with pytest.raises((AssertionError, ValueError)):
        separation.certify(row, b, grid, bank, network.archive(row))
    for n in (2, 15, 96):
        y = np.random.default_rng(n).integers(-20000, 20000, size=(n, 3))
        assert separation.closest_grid(y) == pdist(y, metric="chebyshev").min()


def test_bidirectional_waveform_and_local_control():
    for row in network.read()["levels"]:
        names, ends, _, c = network.incidence(row)
        locations = names[ends].tolist()
        marks = row["twins"]
        ids = [locations.index(v) for v in marks["links"]]
        m = np.array(marks["receiver_by_launch"])
        # Eliminate the face readings to obtain a two-step recurrence
        # in the three independently launched electric pulses.
        previous = np.zeros((len(locations), 3))
        previous[ids] = np.eye(3)
        e = previous.copy()
        gain = 2 / (3 * np.array(row["corners"])[:, None])
        for sample in m:
            np.testing.assert_allclose(e[ids], sample, atol=1e-12, rtol=0)
            previous, e = e, 2 * e - previous - c @ (gain * (c.T @ e))
        assert np.linalg.norm(m[1:, 1, 0]) > 0.01
        np.testing.assert_allclose(m[:, 1, 0], m[:, 2, 0], atol=1e-12, rtol=0)
        # Move at just one of the two receivers instead. The extra
        # unit persists for the entire trace despite free evolution.
        np.testing.assert_allclose(m[:, 1, 1] - m[:, 2, 1], 1, atol=1e-12, rtol=0)
        np.testing.assert_allclose(m[:, 2, 2] - m[:, 1, 2], 1, atol=1e-12, rtol=0)
