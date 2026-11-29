"""Verify the sector-blind orbital read, original starts and all terminal controls."""

import gzip
import json
from math import comb, cos, expm1, log, pi, sin, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return [
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    ]


def rotate(a, b, x, n):
    torque = cross(a, b)
    v = [-pi / 5 * (sqrt(2) * (a[i] + b[i]) / 4 + torque[i] / 4) for i in range(3)]
    angle = sqrt(dot(v, v))
    k = [t / angle for t in v]
    q = n * angle
    return [
        cos(q) * s + sin(q) * c + (1 - cos(q)) * h * dot(k, x)
        for s, c, h in zip(x, cross(k, x), k, strict=True)
    ]


def near(observed, predicted, n, comparisons=5000):
    return abs(observed / n - predicted) <= sqrt(log(2 * comparisons / 0.01) / (2 * n))


def homepage_probability(edges, stop):
    pos = [1.0] + [0.0] * 11
    for _ in range(stop):
        move = [v * (23 / 24) for v in pos]
        for a, b in edges:
            move[b] += pos[a] / 120
        pos = move
    return pos[0]


def verify(data):
    edges = data["edges"]
    assert len(edges) == len(set(map(tuple, edges))) == 60
    assert sorted(k for entry in data["matching"] for k in entry) == list(range(12))
    coords = data["coordinates"]
    conjugate = [
        [x if abs(x) < 1.5 else (-1 if x > 0 else 1) * (sqrt(5) - 1) / 2 for x in a]
        for a in coords
    ]
    basis = [[float(i == j) for j in range(3)] for i in range(3)]
    for (a, b), settings in zip(edges, data["spectra"], strict=True):
        for n in (1, 2, 3):
            tr = sum(
                dot(
                    rotate(coords[a], coords[b], q, n),
                    rotate(conjugate[a], conjugate[b], q, n),
                )
                for q in basis
            )
            assert abs((tr - 1) / 2 - settings["cosines"][n - 1]) < 8e-10
        assert settings["cosines"][2] < 0
        u, meter = settings["initial"], settings["analyzer"]
        assert abs(dot(u, u) - 1) < 4e-10 and abs(dot(meter, meter) - 1) < 4e-10
        p0 = dot(meter, rotate(coords[a], coords[b], u, 3)) ** 2
        p1 = dot(meter, rotate(conjugate[a], conjugate[b], u, 3)) ** 2
        assert p0 < 1e-14 and abs(p1 - 1) < 1e-9
    assert max(s["cosines"][1] for s in data["spectra"]) > 0.32
    error = -expm1(log(0.01 / (2 * 60 * len(data["labs"]))) / data["calibration_shots"])
    joint_lower = (1 - 137 / 65536) ** 12 * (1 - 24 * error)
    assert joint_lower > 0.96079
    print(
        f"Simultaneous 99% conditional calibration gives {joint_lower:.7f} joint correct complete per original single mark."
    )
    for lab in data["labs"]:
        shots = data["calibration_shots"]
        assert len(lab["calibration"]) == 60
        for bank in lab["calibration"]:
            assert bank["native"] == [0, shots] and bank["equalized_reader"] == [0, 0]
        wrong = sum(
            row["tilted"][0] + shots - row["tilted"][1] for row in lab["calibration"]
        )
        assert wrong > 0 and near(wrong, sin(pi / 60) ** 2, 120 * shots)
        for stop, readings in lab["stops"].items():
            n = data["shots"]
            hist = readings["all_original_words"]
            assert len(hist) == 4096 and sum(hist) == n
            by_weight = [
                sum(k for i, k in enumerate(hist) if i.bit_count() == z)
                for z in range(13)
            ]
            singles = by_weight[1]
            assert near(singles, 12 / 4096, n)
            for signs in readings["active_sign_histograms"]:
                assert len(signs) == 17 and sum(signs) == 6 * n
                for j, k in enumerate(signs):
                    assert near(k, comb(16, j) / 2**16, 6 * n)
            for name, arm in readings["arms"].items():
                weights = arm["weight_transition"]
                assert [sum(v) for v in weights] == by_weight
                regs = arm["one_sided_and_partial_records"]
                assert sum(map(sum, regs)) == n
                accepted = regs[6][6]
                assert near(accepted, (1 - 137 / 65536) ** 12, n)
                assert arm["local_disagreements_on_jointly_read_sites"] == 0
                panel = arm["joint_panel_weight"]
                assert (
                    sum(map(sum, panel)) == accepted
                    and sum(panel[i][i] for i in range(13)) == accepted
                )
                if name == "equalized_reader":
                    assert panel[0][0] == accepted
                physical = arm["single_before_after"]
                vote = arm["single_observer_verdict"]
                assert (
                    [sum(v) for v in physical]
                    == [hist[1 << j] for j in range(12)]
                    == [sum(v) for v in vote]
                )
                assert sum(v[14] for v in vote) == 0
                unresolved = sum(v[13] for v in vote)
                assert 0 < singles - unresolved and near(
                    singles - unresolved, (1 - 137 / 65536) ** 12, singles
                )
                physical_home = sum(physical[j][j] for j in range(12))
                remaining = sum(sum(row[:12]) for row in physical)
                yes = sum(sum(row[:12]) for row in vote)
                at_home = sum(vote[j][j] for j in range(12))
                if name != "sector_loss":
                    assert (
                        sum(weights[j][j] for j in range(13)) == n
                        and remaining == singles
                    )
                if name == "native":
                    assert (
                        physical_home == singles
                        and yes == at_home == singles - unresolved
                    )
                if name == "quarter_exchange":
                    assert yes == singles - unresolved and near(
                        physical_home, homepage_probability(edges, int(stop)), singles
                    )
                if name == "sector_loss":
                    assert remaining == physical_home and near(
                        remaining, (5 / 6) ** int(stop), singles
                    )
                    assert at_home == yes and remaining - unresolved <= yes <= remaining
                if name == "equalized_reader":
                    assert yes == 0 and sum(v[12] for v in vote) == singles - unresolved
                if stop == "150":
                    print(
                        lab["seed"],
                        name,
                        "original single marks",
                        singles,
                        "agreed single",
                        yes,
                        "at launch",
                        at_home,
                        "refused",
                        unresolved,
                    )


if __name__ == "__main__":
    verify(json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes())))
