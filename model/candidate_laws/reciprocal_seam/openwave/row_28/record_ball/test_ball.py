"""Compare the conditional records against an independent four-vector calculation."""

import json
from itertools import product
from math import atan, atanh, cos, sin, tan, pi, cosh, sinh, acosh
import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball import read


def test_repeat():
    assert read.record() == json.loads((read.HERE / "record.json").read_text())


def test_sign_and_delay():
    data = json.loads((read.HERE / "record.json").read_text())
    for setting in data["settings"]:
        s = setting["angle"]
        if s:
            assert setting["radial_info"] == 1
        assert abs(setting["angular_info"][0] + setting["mark_ratio"] ** 2 - 1) < 2e-10
        assert setting["angular_info"][1] == setting["angular_info"][0]
        assert abs(4 * setting["odd_probability"] - setting["mark_ratio"] ** 2) < 4e-10
        a, b = [atan(tan(read.H / 2) * cos(s + j * read.D)) for j in (-1, 1)]
        assert abs(setting["phase"] - read.VISITS * (a - b)) < 2e-10
        assert setting["dephased"] == 0
        assert setting["isolated"] == data["settings"][0]["isolated"]


def test_all_signs():
    r = json.loads((read.HERE / "record.json").read_text())
    for family, h in zip(r["families"], [pi / 3, pi / 5], strict=True):
        step = atanh(sin(h / 2))
        c = cos(h / 2)
        assert family["input_basis"][1]["radius"] == 1
        for arm, indices in [("straight", [2] * 4), ("turn", [2, 0, 1, 2])]:
            tree = family[arm]
            assert abs(tree["step"] - step) < 1e-10
            assert len(tree["records"]) == 30
            assert abs(tree["reverse"][0] - c * c / 2) < 1e-10
            assert {x["word"] for x in tree["records"] if len(x["word"]) == 4} == {
                "".join(t) for t in product("+-", repeat=4)
            }
            for node in tree["records"]:
                x = np.zeros(3)
                u = 1.0
                for sign, index in zip(node["word"], indices):
                    d = (1 if sign == "+" else -1) * np.eye(3)[index]
                    v = d @ x
                    x, u = (
                        cosh(step) * x + sinh(step) * (d + v * x / (1 + u)),
                        cosh(step) * u + sinh(step) * v,
                    )
                assert abs(u * u - x @ x - 1) < 1e-12
                assert np.linalg.norm(x / u - node["means"]) < 2e-10
                assert (
                    abs(node["probability"] - (c / 2) ** len(node["word"]) * u) < 1e-10
                )
                assert abs(node["hand"] - 1 / u) < 1e-10
                if arm == "straight":
                    n = node["word"].count("+") - node["word"].count("-")
                    assert abs(node["distance"] - abs(n) * step) < 1e-7


@pytest.mark.parametrize("h", [pi / 5, pi / 3])
def test_optimum(h):
    g = read.opening(0.9)
    source = read.signs(read.marginal(g))
    q = atanh(sin(h / 2))
    for angle in [pi / 6, pi / 4, pi / 2, 2 * pi / 3]:
        for axis in read.PAULI:
            children = read.branch(g, read.analyser(h, angle), axis)
            signs = [read.signs(read.marginal(b)) for _, b in children]
            steps = [read.optical(source, x) for x in signs]
            assert min(steps) <= q + 1e-11
            if angle != pi / 2:
                assert min(steps) < q < max(steps)
            np.testing.assert_allclose(
                sum(p * x for (p, _), x in zip(children, signs, strict=True)),
                source,
                atol=1e-12,
                rtol=0,
            )


def test_guaranteed_front():
    h = pi / 3
    layer = [read.opening(pi / 2)]
    for k in range(1, 5):
        out = []
        for g in layer:
            x = read.signs(read.marginal(g))
            v = (
                np.cross(x, np.eye(3)[np.argmin(abs(x))])
                if np.linalg.norm(x) > 1e-8
                else np.array([0.0, 0.0, 1.0])
            )
            axis = sum(
                w * p for w, p in zip(v / np.linalg.norm(v), read.PAULI, strict=True)
            )
            for prob, b in read.branch(g, read.analyser(h), axis):
                assert abs(prob - 0.5) < 1e-12
                u = read.signs(read.marginal(b))
                assert (
                    abs(read.optical(np.zeros(3), u) - acosh(1 / cos(h / 2) ** k))
                    < 1e-11
                )
                out.append(b)
        layer = out


def test_phase_decoder_and_metric():
    # Invert the two measured hands, not the joint input or angle.
    data = json.loads((read.HERE / "record.json").read_text())

    def contrast(setting):
        values = []
        for _, (x, y, _) in setting["hand_XYZ"]:
            values.append(tan(np.angle(x - 1j * y) / data["visits"]))
        return values[0] - values[1]

    ref = data["settings"][-1]
    raw = []
    for row in data["settings"][1:-1]:
        angular = row["angular_info"][0]
        clock = contrast(row) / contrast(ref)
        assert abs(clock - row["mark_ratio"]) < 3e-10
        assert abs(3 * (1 - clock**2) / angular - 3) < 6e-9
        raw.append(3 * (1 - (row["phase"] / ref["phase"]) ** 2) / angular)
    assert min(np.diff(raw)) > 0.0013

    # Independent curvature contraction of the fitted form, in unit radius.
    import sympy as s

    t, r, u, v = s.symbols("t r u v", real=True)
    x = [t, r, u, v]
    g = [r**2 - 1, 1 / (1 - r**2), r**2, r**2 * s.sin(u) ** 2]

    def gamma(i, j, k):
        return (
            int(i == k) * s.diff(g[i], x[j])
            + int(i == j) * s.diff(g[i], x[k])
            - int(j == k) * s.diff(g[j], x[i])
        ) / (2 * g[i])

    for i in range(4):
        for j in range(i, 4):
            ric = sum(
                s.diff(gamma(k, i, j), x[k])
                - s.diff(gamma(k, i, k), x[j])
                + sum(
                    gamma(k, i, j) * gamma(ell, ell, k)
                    - gamma(k, i, ell) * gamma(ell, j, k)
                    for ell in range(4)
                )
                for k in range(4)
            )
            assert s.simplify(s.trigsimp(ric) - 3 * int(i == j) * g[i]) == 0
