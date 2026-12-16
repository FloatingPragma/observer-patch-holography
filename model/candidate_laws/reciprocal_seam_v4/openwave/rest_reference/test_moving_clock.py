"""Independent checks of pitch, velocity, held clock and observer calibrations."""

import json
from itertools import product

from flint import acb, acb_mat, arb, ctx
import numpy as np
import pytest

from . import moving_clock as t
from .test_branch_ratio import apply


def test_masses_and_observer_scales():
    with ctx.workprec(128):
        for f in (-1, 0):
            row = t.pa.coefficients(f)
            m, x, y = (row[k] for k in ("gap", "lower_q2", "upper_q2"))
            assert abs(t.speed(f, True) - (4 * m * x * y / (x + y)).sqrt()) < arb(
                "1e-9"
            )
            assert abs(t.speed(f, False) - row["speed_squared"].sqrt()) < arb("1e-9")
        assert 0.4469 < t.speed(-1, True) < t.speed(-1, False) < 0.447
        assert 0.445 < t.speed(0, True) < t.speed(0, False) < 0.4452


def check_ray(f, q, k):
    d = arb(2 * f + 3) / 36
    g = arb.pi() / 4
    lower = (acb_mat([[g, -g], [-g, g + d]]) * acb(0, -1)).exp()
    upper = (acb_mat([[g, -g], [-g, g]]) * acb(0, -1)).exp()
    off, rays = t.b.lines(f, q)
    assert 0 < off[0] < off[1] < 0.963 and off[1] - off[0] > 0.01
    ray = dict(
        zip(
            product(range(2), map(int, t.b.OFFSETS)),
            map(lambda u: acb(complex(u)), rays[:, k]),
            strict=True,
        )
    )
    w = apply(ray, lower, upper, arb.pi() + arb(float(q)))
    lam = acb(0, -arb(float(off[k])) - d).exp()
    assert abs(t.pa.norm(ray) - 1) < arb("1e-13")
    assert sum(
        abs(w.get(j, 0) - lam * ray.get(j, 0)) ** 2 for j in w.keys() | ray.keys()
    ) < arb("1e-24")
    return off[k]


def check_clock(row):
    f = row["field"]
    ports = row["fringe"]
    c = (np.array(ports["rates"]) * ports["norms"]) @ t.b.Z.conj() / 4
    assert min(abs(c)) > 0.079 and sum(ports["norms"]) < 8.01
    assert abs(c[0] * c[3] - c[2] ** 2) < 1e-12
    x, y = [p["q"] for p in row["profiles"]]
    assert -0.014 < x < 0 < y < 0.014
    assert abs(ports["half_pitch"] - (y - x) / 2) < 1e-11
    with ctx.workprec(128):
        gap = (check_ray(f, y, 1) - check_ray(f, x, 0)) / 2
        assert abs(gap - ports["half_angle"]) < 1e-11
        # Enclose the propagated rate budget and the independent speed scale.
        v = arb(sum(row["branch_speeds"]) / 2, "3e-13")
        w = arb(ports["half_angle"], "2e-12")
        q = arb(ports["half_pitch"], "4e-12")
        m = arb(row["rest"], "6e-12")
        speed = arb(row["c"], "1e-9")
        clock = (w - v * q) / m
        eps = clock / (1 - (v / speed) ** 2).sqrt() - 1
        assert abs(clock - row["clock"]) < arb("2e-9")
        assert abs(eps - row["epsilon"]) < arb("3e-9")
    if row["matched"]:
        assert abs(np.diff(row["branch_speeds"])[0]) < 1e-10
    else:
        assert x == -y and abs(np.diff(row["branch_speeds"])[0]) > 1e-5


@pytest.fixture(scope="module")
def measured():
    r = t.result()
    saved = json.loads(t.OUT.read_text())
    assert saved["manifest"] == r["manifest"] and saved["sites"] == r["sites"]
    assert r["sites"][4:7:2] == [1370899719, 1370899724]
    for lab, orig in zip(r["laboratory"], saved["laboratory"], strict=True):
        for k, v in lab.items():
            np.testing.assert_allclose(v, orig[k], rtol=0, atol=1e-14)
    for key in ("reports", "matched_controls"):
        for trial, old in zip(r[key], saved[key], strict=True):
            check_clock(trial)
            for k in trial:
                if k == "profiles":
                    for i, p in enumerate(trial[k]):
                        for name, v in p.items():
                            np.testing.assert_allclose(
                                v, old[k][i][name], rtol=0, atol=1e-10
                            )
                elif k == "fringe":
                    for name, v in trial[k].items():
                        np.testing.assert_allclose(v, old[k][name], rtol=0, atol=1e-10)
                elif k in ("field", "swap", "matched"):
                    assert old[k] == trial[k]
                else:
                    np.testing.assert_allclose(trial[k], old[k], rtol=0, atol=1e-10)
    return r


def test_doppler_product(measured):
    assert len(measured["reports"]) == 8
    for trial in measured["reports"]:
        lab = measured["laboratory"][int(trial["swap"])]
        assert abs(trial["beta"] - lab["beta"]) < 1e-10
        lo, hi = lab["epsilon_box"]
        assert -1.7e-8 < lo < 0 < hi < 2e-8
        assert 1.4e-9 < lab["epsilon"] < 1.5e-9
        assert abs(trial["square_root_control"]) < 1e-14
        assert lab["clock_box"][0] - trial["clock"] > (
            7e-8 if trial["field"] else 2.17e-6
        )
        assert (
            abs(lab["clock"] / np.sqrt(1 - lab["beta"] ** 2) - 1 - lab["epsilon"])
            < 1e-14
        )
        assert trial["epsilon"] < (-9.6e-8 if trial["field"] else -2.3e-6)


def test_matched_clocks_at_common_measured_velocity(measured):
    a, b, slow = measured["matched_controls"]
    assert max(slow["branch_speeds"]) < min(a["branch_speeds"]) - 9e-5
    assert 0.000414 < a["clock"] - slow["clock"] < 0.000416
    for row in (a, b):
        assert (
            row["matched"] and max(abs(np.array(row["branch_speeds"]) - 0.15)) < 1e-10
        )
    assert 0.000495 < a["clock"] - b["clock"] < 0.000496
