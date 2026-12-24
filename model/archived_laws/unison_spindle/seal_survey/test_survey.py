"""Tests on archived reports and separate numerical checks on the prediction formulas."""

import json
from math import log

from flint import arb, ctx
import numpy as np
from scipy.integrate import quad

from .. import clock_trial
from . import active, audit, direction, enclose, geometry, hands, larger, plane, records


def saved(name):
    return json.loads((records.HERE / (name + ".json")).read_bytes())


def sample():
    base = clock_trial.ROOTS["spindle"] / "clock_replica"
    key = "L2-108093"
    return "clock", key, base, json.loads((base / "manifest.json").read_bytes())[key]


def test_stock():
    panel, key, pin, r = records.process(sample())
    assert panel == "clock" and pin is None
    tip = r["tip"]
    assert tip["home"] == 276 and tip["children"] == 2 and tip["reset"]
    assert tip["write"] == 34 and tip["delay"] == 24
    np.testing.assert_allclose(
        tip["forecast"], saved("records")["cases"][key]["tip"]["forecast"]
    )
    _, _, path, manifest = sample()
    info, tape, signs = clock_trial.read(path, key, manifest)
    with ctx.workprec(640):
        result = enclose.check(
            enclose.parts(enclose.inputs(info, tape, signs, tip), tip["stake"])
        )
        assert result["slope"] > 1018
    data = geometry.context(tip)
    _, J, H = geometry.jets(data)
    mask = (geometry.SIGNS[:, 2] > 0) != tip["stake"]

    def scalar(p):
        return geometry.contractions(J, H, mask, p)["R"]

    d = (scalar(0.50001) - scalar(0.49999)) / 0.00002
    np.testing.assert_allclose(d, float(result["slope"]), rtol=1e-7)
    # The measured sign is held out of its own forecast.
    assert np.isclose(tip["forecast"], hands.smooth(tip["after_reset"]))


def test_erasure():
    row = saved("records")["cases"]["L2-471093"]["tip"]
    v, b, k, _ = geometry.context(row)
    x = np.array(row["angles"])
    erased = hands.erase(v[None], k[None], x[None], b[None])
    for j in range(3):

        def integrate(m):
            u = x.copy()
            u[j] = np.sign(x[j]) * m
            return (
                np.sqrt(2 / np.pi) * np.exp(-m * m / 2) * hands.probability(v, k, u, b)
            )

        np.testing.assert_allclose(
            quad(integrate, 0, 12)[0], erased[j, 0], atol=1e-11, rtol=0
        )


def test_all_tips():
    data = saved("records")
    ref = saved("enclosures")
    assert (len(data["cases"]), len(data["control"])) == (176, 8)
    assert data["panels"]["all"]["last"]["n"] == 111
    assert len(ref) == 103
    s = []
    for key, r in data["cases"].items():
        if "tip" in r:
            result = geometry.read(r["tip"])["reference"]
            assert result["angular_rank"] == 3 and result["fixed_chart_log_volume"] > 0
            slope = float(ref[key]["slope"].split()[0][1:])
            np.testing.assert_allclose(slope, result["slope"], rtol=1e-8, atol=1e-10)
            s.append(slope)
    assert sum(z < 0 for z in s) == 42


def test_common_length_change():
    cases = saved("records")["cases"]
    key1, key2 = "L2-478093", "L2-792093"
    a, b = [cases[key]["tip"] for key in (key1, key2)]
    for z in (a, b):
        assert z["home"] % 2 and z["delay"] == 23
        assert z["write"] - z["last_before"] == z["stake"] == z["children"] == 1
        assert z["ports"] == [0, 1, 5] and z["quiet"] and not z["reset"]
    assert a["vector"] == b["vector"]
    with ctx.workprec(160):
        data = saved("enclosures")
        R, T = (arb(data[k]["R"]) for k in (key1, key2))
        r, t = (arb(data[k]["slope"]) for k in (key1, key2))
        assert R > 0 and T < 0 and r > 0 and t > 0
        assert r / (2 * R) > arb("0.241")
        assert t / (2 * T) < arb("-0.184")


def test_active():
    _, key, path, report = sample()
    info, tape, signs = clock_trial.read(path, key, report)
    row, error = audit.check_paths(info, tape, signs)
    assert error < 1e-8
    row = tuple(z[:12] for z in row)
    for slots in (True, False):
        audit.check_means(row, slots)
        k, c = audit.expansion(row[0], row[1], row[3], slots)
        args = direction.data(row, slots)
        x = args[0]
        p = hands.smooth((c * np.exp(1j * x @ k.T)).real.sum(1))
        np.testing.assert_allclose(
            np.where(row[-1], p, 1 - p), args[-1], atol=1e-12, rtol=0
        )
        a = direction.result(direction.mesh_bound(*args))
        assert a["lower"] <= a["sample"]
        assert a["lower"] <= audit.check_means(row, slots)["minimum"]
    seq = active.inspect(info, tape, -signs)
    assert seq["calibration"]["n"] == saved("active")["cases"][key]["calibration"]["n"]


def test_scoring():
    cases = saved("direction")["cases"]
    check = saved("audit")
    assert sum(z["n"] for z in check.values()) == 3297
    for key in larger.KEYS:
        for mode in ("slots", "ports"):
            assert check[key][mode]["lower"] > 0.55
            assert check[key][mode]["blind"] < 1e-8
            assert cases[key][mode]["lower"] > log(1000)
            assert saved("plane")["cases"][key][mode]["quadratic"]["upper"] < plane.CUT
    assert saved("larger")["cases"]["spindle"]["L3-3804"]["calibration"]["omit_2"] < 9
    assert saved("active")["panels"]["all"]["tip"]["omit_2"] > 16
