"""Read the committed signed counters without requiring a Collider checkout."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent


def load(name):
    return json.loads((HERE / name).read_bytes())


def test_provenance():
    digest = sha256((HERE / "pulses.json").read_bytes()).hexdigest()
    for path in ["births.json", "all.json"]:
        assert load(path)["pulse_sha256"] == digest
    assert (
        load("marked.json")["source_sha256"]
        == sha256((HERE / "births.json").read_bytes()).hexdigest()
    )


def moment(values, z):
    t = np.arange(len(values), dtype=np.longdouble)
    x = np.array(values, dtype=np.longdouble) * z**t / 10**11
    return np.array([x.sum(), (x * t).sum(), (x * t * t).sum()])


def test_all_returns():
    # Work in log z rather than ordinary derivatives. Use determinant
    # convolution for two losses instead of a matrix solve.
    def times(x, y):
        a, b, c = x
        u, v, w = y
        return np.array([a * u, a * v + b * u, a * w + 2 * b * v + c * u])

    for a, b in zip(
        load("pulses.json")["records"], load("all.json")["panels"], strict=True
    ):
        assert (a["home"], a["full"]) == (b["home"], b["full"])
        for i, z in enumerate((0.7, 0.8, 0.9)):
            s = 9 * (z + 1 / z - 2)
            ds = 9 * (z - 1 / z)
            dds = 9 * (z + 1 / z)
            x, y, w = signals = [moment(r["electric"], z) for r in a["arms"]]
            c = (w - x - y) / 2
            det = times(x, y) - times(c, c)
            rows = [*a["arms"], dict(magnetic_trace=b["triple_trace"])]
            for j, (row, data) in enumerate(zip(rows, [*signals, det], strict=True)):
                k = 1 if j < 3 else 2
                r, u, v = data
                d1 = k / (1 - z) + u / r
                d2 = k * z / (1 - z) ** 2 + v / r - (u / r) ** 2
                local = 4 * pi * sqrt(3) * s * (d2 - d1 * dds / ds) / ds**2
                t, g, _ = moment(a["magnetic_trace"], z) - moment(
                    row["magnetic_trace"], z
                )
                whole = 4 * pi * sqrt(3) * ((k + t / 3) / s - g / (3 * ds))
                assert 0 < local and abs(local - whole) < 3e-8
                if k == 1:
                    assert abs(row["filters"][i]["predicted"] - local) < 1e-10
                    assert abs(row["filters"][i]["observed"] - whole) < 1e-10
                else:
                    assert abs(local - b["triple_prediction"][i]) < 1e-9
                    for arm in b["rows"]:
                        if sum(arm["mask"]) == 2:
                            assert abs(arm["loss"][i] - whole) < 1e-9


def test_two_works():
    q = Q(31, 256)
    for panel in load("all.json")["panels"]:
        ordinary = panel["balanced"][1]
        control = panel["unbalanced"]
        assert ordinary["y_work"] == control["y_work"]
        assert ordinary["lost"] != control["lost"]
        assert all(
            a != b for a, b in zip(ordinary["trace"], control["trace"], strict=True)
        )
        assert all(
            r["first_work"] == ordinary["first_work"] and r["lost"] != ordinary["lost"]
            for r in panel["fixed_bridge"]
        )
        for case in [control, *panel["balanced"], *panel["fixed_bridge"]]:
            x, y = map(Q, case["vacancy"])
            accept = (1 - q) * (1 + q * x + q**2 * y)
            u = (1 - q) ** 3 / accept
            v = q * q * (1 - q) * (1 + x + y) / accept
            assert Q(case["acceptance"]) == accept
            assert Q(case["lost"]) == 1 - u + v
            assert Q(case["bridge"]) == v
            dx = Q(case["y_work"]) - Q(ordinary["y_work"])
            du = Q(case["first_work"]) - Q(ordinary["first_work"])
            dl = Q(case["lost"]) - Q(ordinary["lost"])
            assert (
                dl == (1 - q) ** 2 * dx / (17 - Q(27, 16) - q * q * Q(5, 16)) + 8 * du
            )
            if x == y:
                assert 307118987 * dl == 19537920 * dx
            np.testing.assert_allclose(
                case["predicted"], case["trace"], rtol=0, atol=4e-9
            )


def test_information_and_sign():
    for row in load("births.json")["rows"]:
        x, y, c = row["events"]
        assert [e["accepts"] for e in [x, y, c]] == [49, 7, 49]
        for k in ("whole", "incident"):
            assert Q(c[k]) < Q(x[k]) < Q(y[k])
    for panel in load("marked.json")["panels"]:
        for data in [panel["commissioned"], panel["archived_priority"]]:
            for block in data["offers"]:
                p0 = Q(block["baseline"])
                for test in block["trials"]:
                    dp = Q(test["missing"]) - p0
                    assert 0 <= test["penalty"] <= float(dp * dp / (p0 * (1 - p0)))
                    assert (
                        abs(
                            float(dp) * log(7)
                            - test["information_change"]
                            - test["penalty"]
                        )
                        < 1.1e-12
                    )


def test_single_speeds():
    from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.return_area.angular import (
        read,
        AXES,
    )

    for panel in load("angular.json")["panels"]:
        n = panel["side"] ** 2
        for r in panel["rows"]:
            actual = read(r["signals"], panel["side"])
            target = np.eye(2)
            if r["join"] is not None:
                u = AXES[r["join"]]
                target += 2 * np.outer(u, u) / (n - 1)
            np.testing.assert_allclose(6 * actual, target, rtol=0, atol=2e-8)
            loss = n * (1 - 1 / sqrt(np.linalg.det(6 * actual)))
            assert abs(loss - r["loss"]) < 6e-6
