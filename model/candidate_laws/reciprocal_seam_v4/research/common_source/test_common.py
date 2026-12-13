"""Check the source, finite restriction and calibration by different constructions."""

from collections import defaultdict
import json
from pathlib import Path

import numpy as np
import pytest

from ...dynamics import RATE
from ...runner import check
from ..contact_price import release
from ..group_records import conflict, profile
from ..tie_code.study import prefix
from . import tags, motion, price, escape, gap, clock


def receipt(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_text())


@pytest.mark.parametrize("module", (tags, price, escape, gap, clock, motion))
def test_replay(module):
    check(module.read(), receipt(module))


def test_signs():
    for p in (0, 1):
        a, b = (tags.boundary(p, k) for k in (3, 6))
        np.testing.assert_array_equal(a, 144 * np.eye(3)[[1, 0, 2]])
        np.testing.assert_array_equal(b, 144 * np.eye(3)[[0, 2, 1]])
        for x, r in ((tags.EVEN, -1), (tags.ODD, 1), (tags.UNIFORM, 2)):
            np.testing.assert_allclose((a + b) @ x, 144 * r * x, atol=2e-13)
        for name, x in motion.ARMS.items():
            reading = x @ (a + b) @ x / 1296
            assert abs(x[1] ** 2 - 1 / 3 + 3 * reading) < 1e-14
            # Keep the same charge histogram, destroy coherence between minority locations.
            copied = x**2 @ np.diag(a + b) / 1296
            assert copied >= 0
            if name in ("left", "right"):
                assert abs(copied - 1 / 18) < 1e-14
                assert abs(reading + 1 / 18) < 1e-14
    for v in tags.pairs().values():
        assert abs(v @ v - 1 / 8) < 1e-14
        assert abs(abs(v @ motion.ARMS["left"]) ** 2 - 1 / 8) < 1e-14


def test_full_price():
    # Full orders, no colour reduction. Compress each active swap by permuting rows.
    words, stride, codes, cuts, t, _ = release.setup()
    data = receipt(price)
    assert abs(data["calibration"]["held_ratio"] - 9) < 1e-11
    for case in data["cases"]:
        h = case["incoming"]
        d = ((cuts[:, :-1] + h) ** 2).sum(axis=1) / 108
        ops = []
        for p, label in enumerate(("N", "P")):
            v = t[3 * p : 3 * p + 3].T * [-1, 1, -1]
            hv = d[:, None] * v
            for k in (6, 2):
                u = words.copy()
                u[:, [k, k + 1]] = words[:, [k + 1, k]]
                hv += RATE * (v - v[codes.searchsorted(u @ stride)])
            m = v.T @ hv
            check(price.describe(m), case[label])
            ops.append(m)
        delta = ops[1] - ops[0]
        target = [1, 19, 55] if h == 0 else [7, -11, -11]
        np.testing.assert_allclose(delta, np.diag(target) / 108, atol=3e-13, rtol=0)
        for arm in motion.ARMS.values():
            assert (arm @ delta @ arm > 0) == (h == 0)


def test_sparse_transfer():
    # Include each distinct colour word and its own field in a second propagator.
    r = receipt(motion)
    for key in ("filled", "two"):
        start = r[key]["initial"]
        n = len(r[key]["holders"])
        src = {}
        for w, j, a in tags.columns(0):
            v = [0] * n
            for i, b in zip(start, w, strict=True):
                v[i] = b
            if j:
                src[tuple(v)] = a * (1 if j == 1 else -1) / np.sqrt(2592)
        sign = {w: a for w, j, a in tags.columns(0)}
        for active in r[key]["layers"][:2]:
            src = {
                w: a * np.exp(-1j * sum(f * f for f in prefix(w)) / 108)
                for w, a in src.items()
                if a
            }
            for k in active:
                src = conflict.visit(src, k + 1, "registered")
        amp = defaultdict(complex)
        centre = 0
        for w, a in src.items():
            order = tuple(t for t in w if t)
            centre += abs(a) ** 2 * (prefix(order)[6] - prefix(order)[3]) / 3
            if order in sign:
                loc = tuple(i for i, t in enumerate(w) if t)
                if loc[-1] - loc[0] == 9:
                    layout = tuple(t if t > 3 else 0 for t in w)
                    amp[layout] += a * sign[order] / np.sqrt(48)
        ref = r[key]["readings"][2]["N"]["arms"]["left"]
        assert abs(conflict.norm(amp) - ref["retained"]) < 2e-12
        if key == "filled":
            assert abs(centre - ref["centre"]) < 2e-12


def test_older_camera_and_bounds():
    r = receipt(motion)
    old = receipt(profile)["records"]["registered"]
    for name in ("N", "P"):
        for k, row in enumerate(old):
            a = row[name]["signed"]
            y = r["one"]["readings"][k][name]["arms"]["even"]
            assert abs(y["retained"] - a["three_pairs_and_no_gap"]) < 1e-12
            x = r["filled"]["readings"][k][name]["arms"]["even"]
            assert abs(x["centre"] - a["charges"][1]) < 1e-12
        two = {a["count"]: a[name] for a in r["two"]["readings"]}
        split = {a["count"]: a[name] for a in r["split"]["readings"]}
        assert two[2]["max_retained"] < 0.194
        assert two[8]["max_retained"] < 0.002
        assert two[37]["arms"]["even"]["translated"] > 0
        assert split[16]["arms"]["even"]["retained"] > two[16]["max_retained"]
        for case in (two, split):
            for row in case.values():
                for arm in row["arms"].values():
                    assert arm["retained"] + arm["other"] <= arm["compact"] + 1e-12
                    assert 10 - 1e-12 <= arm["mean_span"] <= 12 + 1e-12
                    assert arm["translated"] <= arm["retained"] + 1e-12


def test_escape_and_gap():
    r = receipt(escape)
    assert len(r["outcomes"]) == 7
    assert 0.50030 < r["max_compact"] < 0.50031
    s = receipt(gap)
    for p, name in enumerate(("N", "P")):
        trial = s["cases"][name]
        a = np.array(trial["sign_changes_ninths"])
        np.testing.assert_array_equal(a[2], [[-10, 0, 0], [0, -9, -1], [0, -1, -6]])
        for k, x in motion.ARMS.items():
            f = 1 + 3 * (x[0] ** 2 if p == 0 else 1 - x[0] ** 2)
            change = np.array(trial["phases"][k])
            assert abs(change[0] - f / 108 + RATE) < 2e-12
            assert (
                abs(
                    change.mean()
                    - f / 108
                    - RATE * (x @ tags.boundary(p, 3) @ x) / 5184
                )
                < 2e-12
            )
            assert change[0] < 0 < change[2]
        np.testing.assert_array_equal(a[0], np.eye(3) * 9)


def test_end_roles():
    from . import ends

    record = ends.read()
    check(record, receipt(ends))
    reduced = receipt(motion)["filled"]["readings"]
    for row, other in zip(record["readings"], reduced[:3], strict=True):
        readings = row["charges"]
        for k in motion.ARMS:
            assert abs(readings[k][1] - other["N"]["arms"][k]["centre"]) < 2e-12
        lo, hi = row["left_fraction_open_interval"]
        for p in (lo - 0.01, lo + 0.01, hi - 0.01, hi + 0.01):
            x, y, z = p * np.array(readings["left"]) + (1 - p) * np.array(
                readings["right"]
            )
            assert (x < 0 < y and z < 0) == (lo < p < hi)
    assert readings["three_route_mixture"][1] < 0
    assert abs(readings["copied_left"][1] - readings["left"][1]) > 0.002


def test_recover_populations():
    # Equal hidden additive shifts must cancel. Check phases and mixtures as well.
    r = receipt(price)
    signs = sum(tags.boundary(0, k) for k in (3, 6)) / 1296
    delta = []
    for row in r["cases"]:
        n, p = np.array(row["square_numerators"]) / 9
        delta.append(np.diag(p - n) / 108)
    cyclic = np.exp(2j * np.pi * np.arange(3) / 3) / np.sqrt(3)
    states = [
        np.outer(x, x.conj()) for x in (*motion.ARMS.values(), cyclic, cyclic.conj())
    ]
    states.append(sum(states) / len(states))
    for rho in states:
        y = 1 / 3 - 3 * np.trace(rho @ signs).real
        d, h = [np.trace(rho @ m).real + 0.17 for m in delta]
        diff = (108 * (d - h) - 30) / 36
        np.testing.assert_allclose(
            [(1 - y - diff) / 2, y, (1 - y + diff) / 2],
            rho.diagonal(),
            atol=2e-14,
            rtol=0,
        )
