"""Independent gate, route and geometry checks for the eleven-point reader."""

import json

import numpy as np
import pytest
from scipy.linalg import expm

from . import rail_motion as m
from .test_motion import same, saved


def test_artifact():
    same(json.loads(json.dumps(m.make())), saved("rail_motion"))


def alternate():
    # Direct local phase prices and transpositions on the 11 positions.
    # Do not use Sector, the launch permutations or stored port assignments.
    a = saved("rail_signals")
    pairs = [(i, j) for i, j, *_ in sorted(a["edges"], key=lambda e: e[-1])]
    height = [0] * 11
    layers = []
    for i, j in pairs:
        t = max(height[i], height[j])
        if len(layers) == t:
            layers.append([])
        layers[t].append((i, j))
        height[i] = height[j] = t + 1
    Z = np.eye(11)
    U = Z.copy()
    for group in layers:
        H = np.diag(np.array([0, 1, 2, 3, 4, 5, 6, 2, 3, 5, 6]) / 108)
        for i, j in group:
            H += np.pi / 4 * np.outer(Z[i] - Z[j], Z[i] - Z[j])
        U = expm(-1j * H) @ U
    return U


def test_without_position_templates():
    U = alternate()
    r = saved("rail_motion")
    for panel in r["panels"].values():
        for i, row in enumerate(panel["probabilities"]):
            truth = abs(np.linalg.matrix_power(U, i)[:, 0]) ** 2
            assert max(abs(truth - row)) < panel["eps"]
    h = r["history"]
    transition = abs(U) ** 2
    path = transition[2, 0] * transition[1, 2] * transition[7, 1]
    assert abs(h["GBAJ_probability"] - path) < h["error"]
    for item in h["trials"]:
        start = r["guide"].index(item["launch"])
        truth = (
            np.linalg.matrix_power(transition, 3)
            if item["marked"]
            else abs(U @ U @ U) ** 2
        )[:, start]
        assert max(abs(truth - np.array(item["counts"]) / h["shots"])) < h["error"]
        assert item["matched"] == h["shots"] * int(not item["flip"])
    assert h["identity_bound"]["GBAJ_any_probability_lower"] < path
    assert h["identity_bound"]["GBAJ_any_failure_upper"] < 0.00726


def test_interference_and_tag_factor():
    U = alternate()
    phase = np.array([1, -1, 1])
    psi = np.array([1, 1, 0]) / np.sqrt(2)
    y = np.kron(U, np.eye(3)) @ np.kron(np.eye(11)[0], psi)
    z = y.reshape(11, 3)
    np.testing.assert_allclose(abs(z @ psi) ** 2, abs(U[:, 0]) ** 2, atol=1e-13)
    assert max(abs(z @ (phase * psi))) < 1e-14
    np.testing.assert_allclose(
        (abs(z * phase) ** 2).sum(axis=1), abs(U[:, 0]) ** 2, atol=1e-13
    )
    # A different coherent tag and a coherent mixture of launch positions.
    q = np.array([1, 1j, -2]) / np.sqrt(6)
    v = (np.eye(11)[0] + 1j * np.eye(11)[7]) / np.sqrt(2)
    gates = np.kron(U, np.eye(3))
    x = gates @ np.kron(v, q)
    x[3:12] = 0
    np.testing.assert_allclose(
        (gates @ x).reshape(11, 3) @ (np.eye(3) - np.outer(q.conj(), q)), 0, atol=1e-13
    )


def test_api_holds_out_forward_readings():
    a = saved("rail_signals")
    for name, b in a["panels"].items():
        c = m.calibrate(
            name,
            a["guide"],
            [e[:2] for e in a["edges"]],
            {k: b[k] for k in ("pilot", "trits")},
        )
        r = m.track(
            c,
            [b["held"][i][2] for i in [0, 2, 1, 7]],
            saved("rail_motion")["clock"][:4],
        )
        assert "".join(e["label"] for e in r["events"]) == "GBAJ"
        assert r["intervals"][2]["velocity"][2][0] > 5.6
        with pytest.raises(ValueError):
            m.locate(c, 10**8)
        with pytest.raises(ValueError):
            m.track(c, [0, 0], [[0, 1], [1, 2]])
        with pytest.raises(ValueError):
            m.directions(np.zeros((10, 12, 4)), 1)


def test_geometry_without_choice_of_origin():
    r = saved("rail_motion")
    X = np.array(r["survey"]["canonical"])
    I = np.eye(11) - np.ones((11, 11)) / 11
    for b in r["panels"].values():
        d = np.array(b["positions"])
        gram = -0.5 * I @ m.distances(d) @ I
        np.testing.assert_allclose(gram, I @ X @ X.T @ I, atol=2e-13)
        assert (np.linalg.eigvalsh(gram) > 1e-10).sum() == 3
    A = X[[2, 1, 7]]
    assert abs(np.linalg.det(A) / 6 - r["survey"]["tetrahedron"]) < 1e-14
    # Reverse the frame, retaining a positive volume.
    assert abs(np.linalg.det(A[:, ::-1]) / 6 + r["survey"]["tetrahedron"]) < 1e-14


def test_recorded_track_and_unmatched_trials():
    from . import rail_reader as reader

    r = reader.load()
    tags = saved("rail_tags")
    a = saved("rail_signals")
    path = reader.histories(r, a, tags, "GBAJ")
    assert path["observed"] == 65236
    assert path["events"][-1] == reader.terminal(r, -240055, -133059)
    assert path["events"][0]["P"]["unit_bearing"] is None
    assert path["secants"]["P"] == r["history"]["GBAJ_conditional_on_clock_transfer"]
    with pytest.raises(ValueError, match="common placement"):
        reader.terminal(r, -240055, 0)
    with pytest.raises(ValueError, match="No such"):
        reader.histories(r, a, tags, "GJJJ")
    t = next(t for t in tags["trials"] if t["marked"])
    t["rows"][0][1][0] = -1
    with pytest.raises(ValueError, match="sightings disagree"):
        reader.histories(r, a, tags, "GBAJ")
