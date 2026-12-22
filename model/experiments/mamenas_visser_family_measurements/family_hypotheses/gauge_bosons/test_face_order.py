import json

import numpy as np

from . import __main__ as e
from . import native_order


def source():
    return json.loads(e.sphere.EXCERPT.read_bytes())


def test_coherent_route_observer_and_full_rank_implication():
    a, b = e.covariant_frames(1)[3:5]
    arms = (a @ b, b @ a)
    # Prepare |+> on the path and each of the three equally likely input columns.
    h = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    joint = np.zeros((2, 3, 3), complex)
    for k, arm in enumerate(arms):
        joint[k] = arm / np.sqrt(2)
    output = np.einsum("ij,jab->iab", h, joint)
    dist = np.sum(abs(output)**2, axis=(1, 2)) / 3
    np.testing.assert_allclose(dist.sum(), 1, atol=1e-13)
    np.testing.assert_allclose(dist[1], e.dark(*arms), atol=1e-13)
    np.testing.assert_allclose(dist[1], (1 - np.trace(arms[0].conj().T @ arms[1]).real / 3) / 2,
                               atol=1e-13)
    assert dist[1] > 0.01 and e.dark(a, a) == 0


def test_frame_gradient_and_matched_link_spectra_and_orientation():
    faces, _ = e.geometry()
    frames = e.covariant_frames(1)
    for signs in e.signs_by_cut(source()):
        for s in range(2):
            local, flat, abelian, actual = [e.links(signs, s, k) for k in
                                           ("material", "flat_frames", "common_axis", "same_booking_backwards")]
            for edge in e.mv.LABELLING:
                np.testing.assert_allclose(np.trace(local[edge]), np.trace(abelian[edge]), atol=1e-12)
                np.testing.assert_allclose(np.linalg.det(abelian[edge]), 1, atol=1e-12)
                np.testing.assert_allclose(local[edge[::-1]], local[edge].conj().T, atol=1e-12)
                np.testing.assert_allclose(actual[edge[::-1]], local[edge], atol=1e-12)
            chart = {(i,j):frames[j] @ u @ frames[i].conj().T for (i,j),u in local.items()}
            for face in faces:
                p = e.contour(face)
                a = e.product(local, p)
                np.testing.assert_allclose(e.product(flat, p), e.EYE, atol=1e-12)
                np.testing.assert_allclose(e.product(local, p[::-1]), a.conj().T, atol=1e-12)
                np.testing.assert_allclose(e.product(chart, p), frames[p[0]] @ a @ frames[p[0]].conj().T, atol=1e-12)


def test_native_and_exchanged_marker_against_full_two_port_kraus():
    left, right = e.mv.SECTORS[0] / 3, e.mv.SECTORS[1] / 3
    operators = e.mv.seam_kraus(e.mv.LABELLING[0], np.sqrt(2))
    for exchange in [0, 1]:
        joint = e.mv.exchange_control(operators, np.kron(left, right), exchange)
        a, b = e.mv.marginals(joint)
        np.testing.assert_allclose([np.trace(e.mv.SECTORS[0] @ q) for q in (a,b)], [1-exchange, exchange], atol=1e-12)
        p, home = e.waypoint_probs(e.signs_by_cut(source())[0], e.geometry()[0][0], 0, exchange)
        assert p == ([0, 0, 0, 1] if exchange else [1, 0, 0, 0]) and abs(home-1) < 1e-12


def test_complete_receipt_held_and_routed_observers():
    d = json.loads((e.HERE / "results.json").read_bytes())
    n = d["shots"]
    assert d["reported_frequencies"] <= e.BOUND
    for lab in d["labs"]:
        for cut in lab["cuts"]:
            for sector in cut:
                for key, x in sector["waypoints"].items():
                    assert all(sum(p)==n and y==n and p[3 if key=="exchanged" else 0]==n for p,y in x)
                for s in sector["settings"].values():
                    assert len(s["faces"]) == 20 and len(s["neighbour_order_dark"]) == len(s["backtrack_dark"]) == 30
                    assert all(sum(p)==n and min(p)>=0 for f in s["faces"] for p in f["colour_outputs"])
    summary = d["summary"]
    assert summary["material"]["resolved_neighbour_orders"] > 0
    assert summary["common_axis"]["resolved_faces"] > 0 and summary["common_axis"]["resolved_neighbour_orders"] == 0
    assert summary["flat_frames"]["resolved_faces"] == 0
    assert summary["same_booking_backwards"]["resolved_backtracks"] > summary["material"]["resolved_backtracks"] == 0
    assert summary["material"]["cross_by_sector"] == [0, 0]
    assert summary["quadrupole"]["cross_by_sector"][0] > 0 and summary["quadrupole"]["cross_by_sector"][1] == 0
    held = d["held_native_single_port"]
    assert len(held["readings"]) == 480 and held["frequencies"] < native_order.CAP
    for row in held["readings"]:
        counts = np.array(row["station_order_input_output"])
        assert counts.shape == (2, 2, 3, 3) and np.all(counts.sum(axis=-1)==n)
        if row["resolved"]:
            assert row["setting"][-2:] == [1, 1]
    assert all(v["resolved"] > 0 for v in held["by_level"].values())

