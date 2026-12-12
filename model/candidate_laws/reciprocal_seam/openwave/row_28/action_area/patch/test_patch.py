"""Independent path, shape and sensitivity checks for the measured bounds."""

from fractions import Fraction as F
from itertools import combinations, pairwise
import json
from math import isclose, sqrt
from . import read


def test_repeat():
    assert read.record() == json.loads((read.HERE / "record.json").read_bytes())


def test_wedge_and_shape():
    record = json.loads((read.HERE / "record.json").read_bytes())
    graph, *_ = read.act.geometry(None)
    three = json.loads((read.HERE / "filter.json").read_bytes())["three"]
    for block, tracks, weights in [
        (record, record["paths"], record["weights"]),
        (record["reweight"], record["paths"], record["reweight"]["weights"]),
        (three, three["transfers"], [1] * 3),
    ]:
        for row in block["station_matrices"]:
            i = row["owner"]
            currents = []
            for track in tracks:
                steps = list(pairwise(track["path"]))
                currents.append(
                    [
                        steps.count((j, i)) - steps.count((i, j))
                        for j in sorted(graph[i])
                    ]
                )
                assert sum(currents[-1]) == 0
                assert list(map(F, track["phases"])) == [F(-len(steps), 108)] * 2
            det = sum(
                weights[j] * weights[k] * (v[0] * w[1] - v[1] * w[0]) ** 2
                for (j, v), (k, w) in combinations(enumerate(currents), 2)
            )
            assert det == row["det"] > 0
            x, y, z = row["entries"]
            # The minimizing Gram is sqrt(det Q) Q^{-1}/2.
            a, b, c = [v / (2 * sqrt(det)) for v in (z, -y, x)]
            assert isclose(a * c - b * b, 0.25)
            assert isclose(a * x + 2 * b * y + c * z, sqrt(det))
            assert 4 * a * x + 2 * b * y + c * z / 4 > sqrt(det)
        assert isclose(
            float(F(block["area_floor"])),
            sum(sqrt(x["det"]) for x in block["station_matrices"])
            / (12 * float(F(block["electric_cost"]))),
        )


def test_missing_transfer():
    f = json.loads((read.HERE / "filter.json").read_bytes())
    tree = f["three"]
    g, *_ = read.act.geometry(None)
    stations = [v["owner"] for v in tree["station_matrices"]]
    for i, j in combinations(tree["transfers"], 2):
        cov, _, _ = read.bound(g, stations, [i, j], [1, 1], F(12))
        # Any positive weights give a factor sqrt(w1 w2)/(w1 L1+w2 L2).
        # AM-GM bounds it by 1/(2 sqrt(L1 L2)).
        lengths = [len(x["path"]) - 1 for x in (i, j)]
        k = sum(sqrt(v["det"]) for v in cov)
        assert 54 * k / (24 * sqrt(lengths[0] * lengths[1])) < float(
            F(f["widest_harmonic_by_first_face"]["15"][0])
        )
