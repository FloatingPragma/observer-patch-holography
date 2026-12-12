"""Independent scalar, symmetry, perturbation and held-orientation checks."""

import gzip
import json
import sys
from unittest.mock import patch
from decimal import Decimal as D
import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.cap_response import (
    complement as joint,
    certify as local,
    measure as m,
)


def packet():
    return json.loads(gzip.decompress(m.RECORD.read_bytes()))


def test_one_mode_and_a_pure_limit():
    for y in (D("0.25"), D("0.26"), D("0.4")):
        grid = local.GRID
        low, high = local.certify([[grid]], [[int(y * grid)]], [grid])
        value = float(y) * float(local.g(y))
        assert float(low) <= value + 1e-12 and float(high) >= value - 1e-12
        if y > D("0.25"):
            s = (1 - D("0.25") / y).sqrt()
            assert abs(float(joint.kernel(s)) - value) < 1e-12


def test_interval_on_perturbed_covariances():
    # Three uncoupled modes in a rotated basis. Reuse one reading while
    # changing the underlying covariance within its counter box.
    G = local.GRID
    r = np.array([1, 2, -1], float)
    R = np.eye(3) - 2 * np.outer(r, r) / (r @ r)
    x = np.array([1.0, 0.8, 0.65])
    p = np.array([0.4, 0.5, 0.4])
    u = np.array([2, -3, 5], dtype=int)
    X, P = [local.digit((R * v) @ R.T) for v in (x, p)]
    low, high = local.certify(X, P, G * u)
    for dx in (-0.4 / G, 0.4 / G):
        for dp in (-0.4 / G, 0.4 / G):
            y = (x + dx) * (p + dp)
            v = (p + dp) / np.sqrt(y) / np.log((np.sqrt(y) + 0.5) / (np.sqrt(y) - 0.5))
            response = v @ ((R.T @ u) ** 2)
            assert float(low) < response < float(high)


def test_sensitivity_and_replay():
    data = packet()
    out = json.loads(joint.OUT.read_bytes())
    results = joint.evaluate(out["measurements"], data)
    assert results == out["intervals"]
    side, along = [results["registered"][i] for i in ("side", "along")]
    assert side[0] > along[1]
    assert side[1] ** 2 * 3840 < (3840 - 688) * local.SCALE**2
    full = results["full"].values()
    assert max(a for a, b in full) <= min(b for a, b in full)
    # A bad trial must not retain the same precision.
    settings = out["measurements"]["registered"]
    spoiled = dict(settings, residual2=[local.GRID**2] * len(settings["frequency"]))
    low, high = joint.certificate(spoiled, settings["probes"]["along"])
    assert low == 0 and high > 1


def rotation(chart):
    # Mapping an incident triangle to its next neighbour around the
    # fivefold pole fixes all triangles by continuation across their edges.
    neighbours = [set() for i in range(chart.F)]
    for a, b in chart.seam_faces:
        neighbours[a].add(b)
        neighbours[b].add(a)
    p = chart.landmark_faces[0]
    ring = neighbours[p]
    assert len(ring) == 5
    a = min(ring)
    b = min(neighbours[a] & ring)
    (c,) = (neighbours[b] & ring) - {a}
    perm = {p: p, a: b, b: c}
    todo = [(p, a, b)]
    done = set()
    while todo:
        t = todo.pop()
        if frozenset(t) in done:
            continue
        done.add(frozenset(t))
        for i in range(3):
            x, y, z = t[i], t[i - 1], t[i - 2]
            (source,) = (neighbours[x] & neighbours[y]) - {z}
            (target,) = (neighbours[perm[x]] & neighbours[perm[y]]) - {perm[z]}
            assert perm.setdefault(source, target) == target
            todo.append((x, y, source))
    order = np.arange(chart.F)
    v = np.array([perm[i] for i in order])
    assert np.array_equal(v[v[v[v[v]]]], order)
    assert np.array_equal(chart.area[v], chart.area)
    return v


@pytest.mark.collider
def test_graph_symmetry_and_angular_calibration():
    graph, _ = m.replay.wire(None)
    data = packet()
    with (
        patch.dict(sys.modules),
        patch.object(sys, "path", [str(m.replay.LDC), *sys.path]),
    ):
        sys.modules.pop("chart", None)
        import chart

        mesh = chart.build(graph, full=True)
        rot = rotation(mesh)
        for s in (0.2, 0.3):
            r = data["cases"][f"full-pentagon-{s}"]
            ids = r["face_ids"]
            p = [ids.index(rot[i]) for i in ids]
            w = np.array(r["weights"])
            assert np.max(abs(w - w[p])) < 20
            u = (
                np.array([r["probes"][k][0] for k in ("side", "along")], float).T
                / local.GRID
            )
            angle = 2 * np.pi / 5
            turn = np.array(
                [[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]]
            )
            assert min(np.max(abs(u[p] - u @ mat)) for mat in (turn, turn.T)) < 1e-10


@pytest.mark.collider
def test_direct_conditional_meter():
    # Check the joint inference against conditional principal angles computed
    # on the cap alone, with no exterior cross-covariances supplied.
    graph, _ = m.replay.wire(None)
    data = packet()
    bounds = json.loads(joint.OUT.read_bytes())["intervals"]
    with (
        patch.dict(sys.modules),
        patch.object(sys, "path", [str(m.replay.LDC), *sys.path]),
    ):
        for name in ("caps", "chart", "vacuum", "screen"):
            sys.modules.pop(name, None)
        import caps
        import chart
        import screen

        for label in ("registered", "full"):
            mesh = chart.build(graph, full=label == "full")
            model = screen.screen_model(mesh)
            r = data["cases"][label + "-pentagon-0.2"]
            ids = r["face_ids"]
            reduced = caps.Reduction(
                model.vac.A_rows(ids), model.vac.B_rows(ids), gauge=True
            )
            for k, (u, _) in r["probes"].items():
                v = np.asarray(u) / local.GRID
                num = reduced.temperature_p(v)
                w = np.asarray(r["weights"]) / local.GRID
                den = m.prior.conditioned(w, v)
                low, high = bounds[label][k]
                assert low <= local.SCALE * num["T"] / den <= high
                perturbation = (
                    6
                    * int(np.ceil(max(model.area)))
                    * np.sqrt(len(ids))
                    / local.GRID
                    * (np.linalg.norm(v) + 1)
                )
                assert perturbation / den < 1e-7
