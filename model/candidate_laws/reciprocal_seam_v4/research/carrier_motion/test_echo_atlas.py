"""Controls on the inversion, stationary alternatives and independent actuations."""

import copy
import json
from itertools import combinations

import numpy as np
import pytest

from . import echo_map, echo_path, echo_score
from .test_motion import same, saved


def test_exact_replay():
    for module in (echo_map, echo_path, echo_score):
        same(
            json.loads(json.dumps(module.make())), saved(module.__name__.split(".")[-1])
        )
    score = saved("echo_score")
    assert score["conversion"][0] < 1 < score["conversion"][1]
    assert score["optical"]["min_individual_residual"] > 0.0505
    for x in score["observers"].values():
        assert x["echo"]["raw_error_bins"] < 0.501
        assert x["echo"]["pair_times"] == [26, 10]
        assert sum(a["histograms"] for a in x["checks"].values()) == 144
        assert max(a["max_error"] for a in x["checks"].values()) < 2.36e-8


def test_blind_maps_against_separate_charge_ranges():
    for t, s in saved("echo_map")["surveys"].items():
        assert (s["contacts"], s["graphs"], s["maps"], s["worst"]) == (10, 26, 8, 7)
        r = saved("echo_atlas")["surveys"][t]
        _, corr = echo_map.read_returns(r)
        links, _ = echo_map.contacts(corr)
        choices = echo_map.candidates(links)
        selected = []
        for loc, graphs in choices.items():
            if any(
                s["test"] not in [echo_map.crossing(e, links) for e in f]
                for f in graphs
            ):
                selected.append(loc)
        assert np.array_equal(selected, [s["absence"]["words"]])
        assert len({tuple(np.rint(np.array(x).ravel())) for x in choices}) == 8
        coords = np.array(saved("wave_map")["receivers"][t]["sites"])
        distance = np.linalg.norm(coords[:, None] - coords[None, :], axis=2)
        assert abs(distance - np.array(s["absence"]["distances"])).max() < 2e-6
        assert np.linalg.matrix_rank(coords, tol=1e-5) == 3
        assert np.linalg.matrix_rank(np.array(s["absence"]["words"])) == 3


def test_corrupt_mirror():
    z = saved("echo_atlas")["surveys"]["B"]
    stationary = copy.deepcopy(z)
    stationary["responses"][1:3] = [z["responses"][0]] * 2
    with pytest.raises(ValueError, match="Unresolved"):
        echo_map.read_returns(stationary)
    z["responses"][1 + 2 * 27][0] += 1000
    with pytest.raises(ValueError, match="Early mixed"):
        echo_map.read_returns(z)


def test_instrument_cannot_turn_deafness_into_geometry():
    q = saved("echo_trial")["surveys"]["A"]["checks"]
    x = q["test"][0]
    assert echo_path.prewrite(x)[0] == 0
    with pytest.raises(ValueError, match="forced"):
        echo_path.prewrite(x[:2] + x[:2] + x[4:])
    assert echo_path.prewrite(x[2:4] + x[2:])[0] == 1
    assert echo_path.prewrite(x[3:1:-1] + x[2:])[0] == -1


def test_timing_and_port_ambiguities():
    frames = saved("echo_path")["receivers"]
    for t, v in frames.items():
        assert len(v["paths"]) == 43
        assert v["gap"] >= 314
        assert v["classes"][-1] == 73
        assert max(v["classes"][:-1]) < 73
        assert set(saved("echo_map")["surveys"][t]["meter"]["arrival"]) == {1, 2}
    optical = saved("echo_score")["optical"]
    a = optical["range_differences"]
    for i, j in combinations(optical["five"], 2):
        assert max(a[i][0] - a[j][1], a[j][0] - a[i][1]) > 0.202


def test_joint_bins_and_rank():
    from . import echo_route

    r = echo_route.make()
    same(json.loads(json.dumps(r)), saved("echo_route"))
    assert r["pair_count"] == 17
    assert max(x["max_residual"] for x in r["all"].values()) < 4e-8
    assert r["shared"]["PVXT"]["bins"] == [-1159862, -1219079]
    assert r["shared"]["VPWZ"]["bins"] == [1670889, 606745]
    for lab in r["surveys"].values():
        for k, rec in lab["routes"].items():
            # A separate rank calculation at four points using anchored
            # distances. The determinant agrees under successive differencing.
            d = np.array(rec["squares"])
            g = (d[0, 1:] + d[1:, 0, None] - d[1:, 1:]) / 2
            assert abs(np.linalg.det(g) - np.linalg.det(rec["gram"])) < 1e-12
            if k == "PVXT":
                assert np.linalg.eigvalsh(g)[0] > 0.01
                assert np.linalg.det(g) > 0.22
                assert rec["least_interval"][0] > 0.1052
                assert rec["history"] == "PPVXTT"
                # Discharge the interval hypotheses of EchoAtlas.threeMoves.
                m = np.asarray(rec["gram"])
                err = 2 * r["squared_radius"]
                assert m.diagonal().min() - err > 0.9998
                assert abs(m - np.diag(m.diagonal())).max() + err < 0.4474
            else:
                assert abs(np.linalg.det(g)) < 1e-5
                assert rec["history"] == "VVPWZZ"


def test_detect_swapped_receipts():
    from . import echo_route

    trial = saved("echo_steps")
    p, q = trial["paired"][0][:2]
    p[1], q[1] = q[1], p[1]
    with pytest.raises(ValueError, match="Incompatible"):
        echo_route.joint(trial["paired"], saved("echo_path"), trial["surveys"])


def test_direct_electric_term_on_home_seam():
    # The scored detector measures the increment after handoff.
    # Including the direct electric term instead translates the pilot
    # bins on one side of the home seam, by a whole number of bins.
    import networkx as nx

    from .wave_map import line

    data = saved("echo_checks")
    source = saved("compass_source")
    pilots = saved("echo_trial")["surveys"]
    for t, opened in data["opened"].items():
        g = nx.Graph()
        home, port = opened["pick"]
        for a, b, p, q, *_ in source["arms"]:
            if a + b != "YT":
                g.add_edge(a, b)
                if (a, p) == (home, port) or (b, q) == (home, port):
                    target = b if a == home else a
        assert nx.is_tree(g)
        g.remove_edge(home, target)
        far = nx.node_connected_component(g, target)
        assert "P" not in far
        shift = opened["home_gain"] * 10**6
        assert shift.is_integer()
        row = pilots[t]["pilots"][-1]
        raw = {
            i: v - int(shift) * (name in far)
            for (i, v), name in zip(row.items(), opened["names"], strict=True)
        }
        assert raw != row
        assert line(raw)[1] == line(row)[1]


def test_height_enclosure_and_figure():
    from . import echo_height
    from .registration import HERE

    assert echo_height.make() + "\n" == (HERE / "echo_height.svg").read_text()
    for item in saved("echo_route")["surveys"].values():
        for label, route in item["routes"].items():
            lo, hi, centre = echo_height.certify(route, label)
            g = np.asarray(route["gram"])
            assert (
                abs(float(centre) - np.linalg.det(g) / np.linalg.det(g[:2, :2])) < 1e-12
            )
            assert lo < centre < hi
            assert (lo > 0) == (label == "PVXT")
