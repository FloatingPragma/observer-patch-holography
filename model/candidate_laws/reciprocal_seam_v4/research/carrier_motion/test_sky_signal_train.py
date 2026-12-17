"""Controls on spatial support, finite response and the price of the angular comparison."""

from itertools import pairwise, product
from math import pi, sqrt

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam import electric as e

from . import sky_signal as s
from . import sky_signal_train as train
from .test_motion import same, saved


def test_calibrated_preparation():
    # Realize a calibrated static reference for all branches. Auxiliary
    # positive singles feed one unit each into every initial double.
    p = saved("sky_signal_writes")["prepared_extension"][-1]
    train_edges = [
        tuple(tuple(sorted(map(tuple, h))) for h in edge) for edge in p["train"]
    ]
    graph = nx.Graph()
    vertices = {}
    for x in range(-5, 4):
        for y in range(-4, 73):
            for k in range(6):
                tri = tuple(
                    sorted(
                        ((x, y), s.add((x, y), s.RAYS[k - 1]), s.add((x, y), s.RAYS[k]))
                    )
                )
                for z in [tri[:2], tri[1:], (tri[0], tri[2])]:
                    if z in vertices and vertices[z] != tri:
                        graph.add_edge(tri, vertices[z])
                    else:
                        vertices[z] = tri
    assert all(graph.has_edge(*pair) for pair in train_edges)
    active = set(sum(train_edges, ()))
    # Each strict pair has three incident contacts at both holders.
    assert all(graph.degree[h] == 3 for h in active)
    assert graph.subgraph(active).number_of_edges() == len(train_edges)
    for reverse in ([False] * 64, [True] * 64, [False, True] * 32):
        spare = iter(sorted(set(graph) - active))
        loads = dict.fromkeys(graph, 4)
        links = e.ElectricField(list(graph.edges()))
        for flag, (left, right) in zip(reverse, train_edges, strict=True):
            a, b = (right, left) if flag else (left, right)
            loads[a], loads[b] = e.DOUBLE, e.VACANT
            for _ in range(3):
                q = next(spare)
                loads[q] = 1
                route = nx.shortest_path(graph, q, a)
                for i, j in pairwise(route):
                    links._put(i, j, links.read(i, j) + 1)
        assert links.divergence() == {i: e.CHARGE_THIRDS[j] for i, j in loads.items()}
        for i, j in train_edges:
            old = links.read(i, j)
            terms = e.repair_terms(loads[i], loads[j], old)
            assert sorted(int(t.flux - old) for t in terms) == sorted(
                [0, 0, *([3 if loads[i] == 6 else -3] * 2)]
            )
            t = terms[0]
            links.apply_term(i, j, t)
            loads[i], loads[j] = t.left, t.right
        assert links.divergence() == {i: e.CHARGE_THIRDS[j] for i, j in loads.items()}


def test_spare_without_image_or_tail():
    # A Fourier integral with more characters than twice the polynomial
    # degree exactly averages the polynomial, up to floating roundoff.
    first = saved("sky_signal_train")["panels"][0]
    n, r = 2, 4
    size = 2 * 24 * r * r + 31
    p = 2 * pi * np.arange(size) / size
    H = (
        15 + np.cos(p[:, None]) + np.cos(p[None, :]) + np.cos(p[:, None] - p[None, :])
    ) / 18
    G = np.fft.ifft2(H ** (24 * r * r)).real

    def kernel(m):
        return 2 * G[0, m] - G[0, m - 1] - G[0, m + 1]

    row = s.NORM * r**3.5 * np.array([kernel(2 * r - j) for j in range(2 * n)])
    for key, orient in [
        ("aligned", np.ones(4)),
        ("alternating", np.array([1, -1, 1, -1])),
    ]:
        law = np.array(
            [row @ (np.array(choice) * orient) for choice in product([0, 3], repeat=4)]
        )
        recorded = first["one_patch"][key]["spare"]
        assert abs(law.mean() - recorded["mean"]) < 1e-12
        assert abs(law.std() - recorded["write_sd"]) < 1e-12


def test_controls_and_bounded_angular_cost():
    report = saved("sky_signal_train")
    same(train.make(), report)
    for panel in report["panels"]:
        x = panel["equal_area_copies"]
        assert x["aligned"]["mean_total_squared_parallel"] < 0.000561
        assert x["aligned"]["z_field"] == -x["reversed"]["z_field"]
        assert x["aligned"]["write_sd"] == x["alternating"]["write_sd"]
        assert x["blank"]["mean_total_squared_parallel"] == 0
        y = panel["one_patch"]
        for detector in ("parallel", "near", "spare"):
            assert y["aligned"][detector]["mean"] == -y["reversed"][detector]["mean"]
            assert y["blank"][detector]["mean"] == 0
    last = report["panels"][-1]
    m = last["one_patch"]
    assert m["aligned"]["near"]["mean"] > 0.0096
    assert m["aligned"]["spare"]["mean"] < -0.0068
    assert abs(m["alternating"]["spare"]["mean"]) < 0.000004
    assert (
        abs(
            report["limiting_aligned_means"]["spare"]
            / report["limiting_aligned_means"]["near"]
            + 2 / np.e
        )
        < 1e-14
    )
    assert (
        abs(
            last["equal_area_copies"]["aligned"]["z_field"]
            - report["limiting_aligned_means"]["equal_area_z"]
        )
        < 5e-6
    )
    # Reversing the alignment at half the longitudes sends the
    # same spatial profiles to zero z reading, with unchanged cost.
    N = last["N"]
    z = (2 * np.arange(N) + 1) / N - 1
    test = sum(sqrt(1 - t * t) * (-1) ** j for t in z for j in range(N))
    assert abs(test) < 1e-14


def test_patch_limit_before_bearing_limit():
    # At N² fixed bearings refine the spatial mesh to 1/(m N)².
    # Only 2m of the allowed consecutive bonds are driven in a patch.
    a, _, side = s.chart(saved("field_footprints")["cases"][1])
    local = side[1358954730, 1358954731][::-1]
    limit = 3 * train.UNIT / 8
    previous = float("inf")
    for n in (2, 4, 8, 16):
        target = 3 * train.UNIT / n
        last_error = float("inf")
        for m in (1, 4, 16):
            z = train.filter_row(m * n, a, {"receiver": local})["receiver"][: 2 * m]
            mean = 1.5 * z.sum()
            error = abs(mean / target - 1)
            assert error < last_error
            last_error = error
            weighted_variance = 2.25 * (z @ z) * m * n**2 / train.UNIT**2
        assert abs(weighted_variance - 4.5) < 0.0025 and error < 0.00027
        # Average the projection directly over the list of polar cosines.
        angular = (
            target
            * sum(sqrt(1 - ((2 * k + 1) / n - 1) ** 2) for k in range(n))
            / (2 * pi)
        )
        assert limit < angular < previous
        previous = angular
    assert abs(angular - limit) < 0.000012
