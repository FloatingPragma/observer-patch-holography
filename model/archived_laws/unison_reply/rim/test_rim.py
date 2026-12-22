"""Frozen predictions, independent word decoding and comparisons of the delivered views."""

import base64
import json
from math import log
import zlib

import numpy as np
import pytest
from scipy.linalg import expm

from ...unison_spindle import law as spindle
from .. import front, readout
from ..crossing import predict
from . import (
    ancestry,
    branch,
    field,
    forecast,
    fresh,
    ordinary,
    response,
    run,
    score,
    survey,
)


def saved(name):
    return json.loads((run.HERE / (name + ".json")).read_bytes())


def check(x, y):
    if isinstance(y, dict):
        assert set(x) == set(y)
        for k in y:
            check(x[k], y[k])
    elif isinstance(y, list):
        for a, b in zip(x, y, strict=True):
            check(a, b)
    elif isinstance(y, float):
        assert x == pytest.approx(y, abs=2e-10, rel=1e-10)
    else:
        assert x == y


def test_preparation_and_clock():
    data = run.load()
    expected = saved("survey")["entropy"]["plus"]
    for key, (i, t, h) in data.items():
        panel, x, y, z = key
        ref = data["a000"][1]
        for end, other in (("lo", "hi"), ("hi", "lo")):
            want = ref[end][:3].copy()
            for digit, e in [(x, 10), (y, 5)]:
                if digit == "1":
                    want[2, e] = ref[other][2, e]
            if z == "1":
                mean = (ref[end][2, 15] + ref[other][2, 15]) / 2
                want[2, 15] = (
                    mean + (-1 if end == "lo" else 1) * 5 * np.pi * np.sqrt(3) / 4
                )
            np.testing.assert_allclose(t[end][:3], want, rtol=0, atol=1e-12)
            if panel == "b":
                origin = data["a" + key[1:]][1]
                row = origin[end][3].copy()
                row[20] = origin[other][3, 20]
                np.testing.assert_array_equal(row, t[end][3])
        assert h[2, 12] == (1 if z == "0" else -1)
        port, link, cross = predict.inputs(i, t)
        angles = (t["lo"][2] - t["hi"][2]) / np.sqrt(12)

        def pulse(e):
            return expm(1j * angles[e] * predict.ports.H[port[e]])

        reset = front.field.RESET
        amp = (
            reset.conj()
            @ pulse(15)
            @ pulse(11)
            @ link
            @ pulse(9)
            @ expm(-1j * spindle.G * np.pi / 6)
            @ reset
        )
        assert abs(amp) ** 2 == pytest.approx(expected[int(z)], abs=1e-12)


def test_local_field_and_mixing():
    value = field.report()
    check(value, saved("field"))
    for k, panel in value["panels"].items():
        np.testing.assert_allclose(
            panel["singular"], [0.0756627975, 0.0461605726], atol=1e-10, rtol=0
        )
        for name, row in panel["columns"].items():
            _, x, y, _ = map(int, name.replace("a", "0").replace("b", "1"))
            assert row["changed"] == {e: j for e, j in [("10", x), ("5", -y)] if j}
            assert row["curl"] == -y and row["residual"] < 1e-10
            np.testing.assert_allclose(
                row["P"], [0.0461605726 * x, -0.0756627975 * y, 0], atol=1e-10, rtol=0
            )
        if k.startswith("a"):
            assert panel["missing"] == ["a01" + k[1]]
            continue
        assert not panel["missing"]
        for part, ref in dict(
            A=[-0.00798020, -0.01664793, -0.01572166, 0.01081190],
            mixed=[-0.001871871, 0.000975995, -0.001728565, -0.002929415],
            corrected=[-0.000073372, -0.000019787, -0.000179087, -0.000143715],
            ratio=[1.00268924, 1.00353176],
        ).items():
            np.testing.assert_allclose(panel[part], ref, rtol=0, atol=1e-7)
    for part in ("A", "B", "mixed"):
        np.testing.assert_array_equal(
            value["panels"]["b0"][part], value["panels"]["b1"][part]
        )


def test_journal_imports_and_source_entropy():
    value = survey.report()
    check(value, saved("survey"))
    data = branch.load()
    for key, group in value["groups"].items():
        assert group["uniform"] == {"00": 17, "01": 16, "10": 18, "11": 17}[key[1:]]
        assert group["prefix_counts15"] == [1] * min(6, group["writes"] + 1) + [
            4
        ] * max(0, group["writes"] - 5)
        assert group["first_import_difference15"] == (None if key == "a01" else 6)
        assert group["active_alternatives"] == (
            {"12": 4, "13": 2} if key[1] == "1" else {"11": 2, "12": 4, "13": 2}
        )
        if key[1] == "1":
            assert set(group["neighbors12"].values()) == {1}
        else:
            for z in "01":
                for u in "lh":
                    row = readout.project(data[key + z + u], 11, 4)
                    visit = row["orders"][-1]
                    assert (visit.index(16) < visit.index(12)) == (u == "l")
    p, q = value["entropy"]["plus"]
    assert 0.83 < p < 0.84 and 0.01 < q < 0.02

    def derivative(record):
        def ent(t):
            x, y = 0.5 - t, 0.5 + t
            masses = [x * p, x * (1 - p), y * q, y * (1 - q)]
            if record == "sign":
                masses = [sum(masses[::2]), sum(masses[1::2])]
            return -sum(r * log(r) for r in masses)

        return (ent(0.000001) - ent(-0.000001)) / 0.000002

    assert derivative("full") == pytest.approx(
        value["entropy"]["full_slope"], abs=1.0e-9
    )
    assert derivative("sign") == pytest.approx(
        value["entropy"]["sign_only_slope"], abs=1.0e-9
    )


def test_ancestry_and_calibration_obstruction():
    counts = json.loads(json.dumps(ancestry.report()))
    check(counts, saved("ancestry"))
    assert sum(counts["counts"].values()) == 480
    assert all(
        g == dict(distinct=1, answers=[-1, 1]) for g in counts["groups"].values()
    )
    assert [counts["intervals"]["slots"][s] for s in ("plus", "minus")] == [22, 33]
    for panel in "ab":
        for rule in ("neighbors", "loops"):
            assert [
                counts["branches"][panel + "0" + k][rule]
                for k in ("0l", "0h", "1l", "1h")
            ] == [32, 39, 35, 39]
    for s in [
        abs(saved("survey")["entropy"][k]) for k in ("full_slope", "sign_only_slope")
    ]:
        k = 2 * s / 11
        assert max(abs(7 * k - s), abs(4 * k - s)) == pytest.approx(3 * s / 11)


def test_ordinary_differences():
    value = response.report()
    check(value, saved("response"))
    assert value["totals"] == dict(
        all=175,
        flipped=175,
        same_except_sign=121,
        order=54,
        mask=15,
        first_gain=16,
        first_meter=16,
        first_loop=12,
        remote=12,
        immediate_gain=16,
        immediate_loop=12,
        stop=7,
    )
    assert value["max_error"] < 1e-9
    assert value["first"] == "2010001-02-09"
    delayed = []
    for name, r in value["cases"].items():
        if r["remote"]:
            assert r["remote"]["write"] == r["first_gain"] + 1
            assert r["first_gain"] <= r["mask"] <= r["remote"]["write"]
            if r["mask"] > r["first_gain"]:
                delayed.append(name)
    assert delayed == ["2010002-01-14", "2010004-18-05"]


def test_fresh_with_covered_observations():
    predictions = forecast.report()
    check(predictions, saved("forecast"))
    value = score.report()
    check(value, saved("score"))
    assert value["single"]["correct"] == 14 and value["paired"]["correct"] == 8
    # Decode the peer words directly and audit that only detector errors
    # separate these readings from the saved conditional expectations.
    targets = forecast.targets()
    samples = dict(fresh.load())
    for job, a, b in ordinary.load():
        name = ordinary.name(job)
        if name not in targets:
            continue
        r = targets[name]
        k, v = r["write"] - 1, r["site"]
        for side, ((i, t, h), (oi, ot, oh)) in enumerate(zip(samples[name], (a, b))):
            assert i["faces"] == oi["faces"]
            for field_name in t:
                end = k if field_name in ("close", "rate") else k + 1
                np.testing.assert_array_equal(t[field_name][:end], ot[field_name][:end])
            np.testing.assert_array_equal(h[: k + 1], oh[: k + 1])
            w = np.frombuffer(
                zlib.decompress(base64.b64decode(i["records"])), dtype="u1"
            ).reshape(20, -1, 3)
            edges = r["edges"]
            meter = t["close"][k, edges].copy()
            for idx, e in enumerate(edges):
                u, other = front.field.layout(i).pair[e]
                slot = t["lab"][k, u].tolist().index(other)
                j = int(w[u, k, slot])
                meter[idx] -= j // 3 % 3 - j // 27
            measured = np.r_[meter, t["rate"][k, i["faces"][v]].ravel()]
            # The seed is used in this post-score check only.
            noise = np.random.default_rng(
                [20261220, 184, int(job[0]), job[1] + 1, job[2], side]
            )
            corners = noise.normal(size=(12, 4))[i["faces"][v]]
            errors = np.r_[noise.normal(size=30)[edges], corners.ravel()] * np.sqrt(3)
            predicted = predictions["cases"][name]["ab"[side]]
            np.testing.assert_allclose(measured - errors, predicted, atol=1e-9, rtol=0)
            np.testing.assert_allclose(
                measured,
                score.vector(samples[name][side], predictions["cases"][name]),
                atol=1e-12,
                rtol=0,
            )
