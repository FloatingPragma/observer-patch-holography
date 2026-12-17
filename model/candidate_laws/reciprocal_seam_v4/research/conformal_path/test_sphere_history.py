"""Checks for the all-owner and boundary reconstructions."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import boundary_records as boundary
from . import sphere_history as sphere


def saved(name):
    return json.loads(Path(__file__).with_name(name + ".json").read_bytes())


def test_all_counts_and_the_root_at_the_upper_endpoint():
    stored = saved("sphere_history")
    assert stored == [sphere.counts(i) for i in (1, 2, 3)]
    assert [r["minimum_common"] for r in stored] == [10, 37, 151]
    assert [r["common_between_4_and_5"] for r in stored] == [1, 3, 13]
    # Roots 20, 23, 25. Endpoints must be excluded from the open band.
    p = [-20 * 23 * 25, 20 * 23 + 20 * 25 + 23 * 25, -68, 1]
    assert sphere.above(p, 20) == 2 and sphere.above(p, 25) == 0


def test_icosahedral_action_and_visible_subspaces():
    # Every oriented image of a base triangle is represented. Elementary
    # sanity check of the group average bound on actual eigenspaces.
    faces = {frozenset(t) for t in sphere.base()}
    for g in sphere.symmetry():
        assert {frozenset(g[i] for i in t) for t in sphere.base()} == faces
    mesh = sphere.Sphere(4)
    n = len(mesh.ids)
    incidence = np.eye(n)
    row = np.array([incidence[i] - incidence[j] for i, j in mesh.edges])
    mass = np.array([len(r) / 6 for r in mesh.adj])
    k = row / np.sqrt(mass)
    w, u = np.linalg.eigh(k.T @ k)
    groups = np.flatnonzero(np.diff(w) > 1e-9) + 1
    start = mesh.blocks[0]
    # The unique small triangle fixed by a third-turn around the face center.
    fixed = (start[1, 1], start[1, 2], start[2, 1])
    keys = list(mesh.ids)
    orbit = set()
    for g in sphere.symmetry():
        tri = frozenset(
            mesh.ids[tuple(sorted((g[a], j) for a, j in keys[i]))] for i in fixed
        )
        orbit.add(tri)
    assert len(orbit) == 20
    assert orbit <= {frozenset(t) for t in mesh.triangles}
    for i, j in zip(groups, [*groups[1:], len(w)], strict=True):
        avg = np.zeros((j - i, j - i))
        for tri in orbit:
            x = (u[:, i:j] / np.sqrt(mass)[:, None])[list(tri)]
            a = x[1:] - x[:1]
            _, s, v = np.linalg.svd(a, full_matrices=False)
            q = v[s > 1e-9]
            avg += q.T @ q / 20
        assert np.max(np.linalg.eigvalsh(avg)) < 2 / 3 + 1e-9


def test_boundary_including_hidden_mode_and_wrong_orientation():
    data = saved("boundary_records")
    assert [boundary.trial(i) for i in range(1, 6)] == data
    assert data[2]["hidden_detected_by_strips"] > 0
    g = sphere.Sphere(4)
    # Check every basis input at both ends of the second-order recurrence.
    edges = g.sides | g.strips
    bad = None
    for t in (0, 1):
        for i in range(len(g.adj)):
            initial = [[0] * len(g.adj) for _ in range(2)]
            initial[t][i] = 1
            samples = list(boundary.wave(g, *initial, 4))
            recorded = [boundary.differences(x, edges) for x in samples]
            assert boundary.recover(g, recorded) == [
                boundary.differences(x, g.edges) for x in samples[1:3]
            ]
            if bad is None and i == g.tip:
                bad = recorded
    assert bad
    e = next(e for e in g.sides if g.tip in e)
    bad[0][e] = -bad[0][e]
    with pytest.raises(ValueError, match="cycle"):
        boundary.recover(g, bad)


def test_response_moments_without_a_frequency_fit():
    g = sphere.Sphere(4)
    # Obtain Gram data by the actual seam phase step. Recover integer
    # moments of 5w via z=90(1-cos(phi)) and repeated even differences.
    from . import phase_source, phase_transfer

    edge_list = sorted(g.edges)
    degree = [len(row) for row in g.adj]
    for e, _ in g.representatives():
        j = edge_list.index(e)
        col = phase_source.returns(degree, edge_list, j, [j], 13)[j]
        _, r = phase_transfer.moments(col)
        for exact in g.moments(e, 10):
            assert (
                abs(5 * r[0] - 2 * phase_source.WORK * exact) < phase_source.WORK // 10
            )
            r = [45 * (2 * r[x] - r[abs(x - 1)] - r[x + 1]) for x in range(len(r) - 1)]


def test_boundary_uses_two_different_inputs_to_predict_one_hidden_seam(monkeypatch):
    from . import boundary_pointers as pointers

    data = saved("boundary_signs")
    fresh = pointers.prepare()
    target = pointers.direct()
    w, rows = pointers.operators()
    phi = 2 * np.arcsin(np.sqrt(w) / 6)
    spectral = 9 / np.sqrt(w * (1 - w / 36))
    assert set(data["A"]["single"]) != set(data["B"]["single"])
    assert set(data["A"]["joint"]) != set(data["B"]["joint"])
    report = saved("boundary_prediction")

    # The target line and all oscillator data are unavailable during inference.
    def forbidden():
        raise AssertionError("Inference requested chart response or target")

    monkeypatch.setattr(pointers, "operators", forbidden)
    monkeypatch.setattr(pointers, "direct", forbidden)
    *_, x, y = pointers.geometry()[1]
    hidden = pointers.address(x, y)
    for observer, record in data.items():
        assert hidden not in record["single"]
        for kind, panel in record.items():
            for name, measurements in panel.items():
                assert hidden not in name.split("/")
                np.testing.assert_allclose(
                    measurements, fresh[observer][kind][name], atol=2e-12, rtol=0
                )
        table = pointers.covariance(record, observer)
        for (s, t), reading in table.items():
            expected = np.exp(-1j * np.outer(range(4), phi)) @ (
                rows[s] * rows[t] * spectral
            )
            np.testing.assert_allclose(reading, expected, atol=3e-11, rtol=0)
        v = pointers.infer(record, observer)
        np.testing.assert_allclose(v, target, atol=5e-9, rtol=0)
        np.testing.assert_allclose(
            pointers.hit(v), report[observer]["prediction"], atol=1e-12, rtol=0
        )
        np.testing.assert_allclose(
            pointers.hit(v), report["direct"], atol=3e-11, rtol=0
        )
        assert report[observer]["error_bound"] < 3.22e-6
        bad = pointers.hit(pointers.infer(record, observer, True))
        assert abs(bad[0] - pointers.hit(v)[0]) > 0.39
