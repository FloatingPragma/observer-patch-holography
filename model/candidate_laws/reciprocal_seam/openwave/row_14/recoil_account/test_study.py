"""Check prices from signs and currents rather than the complex pulse solver."""

from fractions import Fraction as F
import json
import numpy as np
from . import study as s

R = json.loads((s.HERE / "result.json").read_bytes())


def test_release():
    s.check(s.run(), R, {}, floats=1e-8)


def z(a):
    return complex(*(2 * x - 1 for x in a))


def test_observed():
    t, _, D, f, _ = s.base.chart()
    for case in R["layouts"]:
        r = case["holders"]
        head = case["station"]
        weights = [float(F(y["weight"])) for y in case["paths"]]
        assert abs(sum(weights) - 1) < 1e-12 and min(weights) > 0
        H = np.zeros((len(weights), len(t.seams)))
        for h, y in zip(H, case["paths"], strict=True):
            p = y["path"]
            assert p[0] == r[3] and p[-1] not in r and len(set(p)) == len(p)
            for i, j in zip(p, p[1:]):
                h[t.seams.index(tuple(sorted([i, j])))] = np.sign(j - i)
        a = weights @ H
        np.testing.assert_allclose(D[r] @ a, np.eye(9)[3], atol=1e-12)
        np.testing.assert_allclose(f.c.T @ a, 0, atol=1e-12)
        assert abs(np.linalg.norm(a, ord=1) - float(F(case["length"]))) < 1e-12
        assert abs(a @ a - float(F(case["resistance"]))) < 1e-12
        # A single route cannot cancel every face circulation.
        assert (
            min(
                np.linalg.norm(f.c.T @ h)
                for h in H[H[:, t.seams.index((r[3], head))] == 0]
            )
            > 0
        )
        initial = np.zeros(80)
        initial[r] = [-3, 1, 1, -3, 1, 1, 0, 1, 1]
        for record in case["records"]:
            E = np.linalg.pinv(D) @ initial
            if record["first"] == "U":
                E[t.seams.index((r[0], r[6]))] += 3
            for k, b in enumerate(record["banks"]):
                y = [z(v) for v in b["driven"]]
                assert min(map(abs, y)) > 0.52
                phase = np.angle(np.array(y) * np.conj(z(b["idle"])))
                assert max(abs(phase)) < 0.45
                beta = 6 * phase
                vals = beta - np.sum(H * H, axis=1) / 2
                for i, p in enumerate(case["paths"]):
                    if k != 2 and p["path"][-1] == head:
                        vals[i] = beta[i] / 2 - H[i, t.seams.index((r[3], head))] / 2
                A = E.copy()
                if k == 1:
                    idx = t.seams.index((14, 17) if head == 19 else (40, 43))
                    A += f.c[:, case["face"]] * f.c[idx, case["face"]]
                np.testing.assert_allclose(vals, H @ A / 3, atol=4e-9, rtol=0)
                assert abs(-(weights @ vals) - a @ a / 2 - b["gap"]) < 4e-9
                assert b["error"] < 0.000616
            assert abs(float(F(record["gap"])) - record["banks"][0]["gap"]) < 1e-9


def test_prices():
    _, _, D, _, _ = s.base.chart()
    for c in R["layouts"]:
        r = c["holders"]
        gaps = []
        for row in c["records"]:
            a = row["first"] == "L"
            for label, p in zip(["neutral", "positive"], [-3, 0], strict=True):
                q = [-3 * a, 1, 1, p, 1, 1, -3 * (not a), 1, 1]
                field = np.linalg.lstsq(D[r], q, rcond=None)[0]
                assert abs(field @ field / 18 - float(F(row[label]))) < 1e-12
            gap = F(row["neutral"]) - F(row["positive"])
            gaps.append(gap)
            assert gap == F(row["gap"])
            assert abs(row["margin"] - float(gap - F(1, 6))) < 1e-9
            assert gap - F(1, 3) < 0
        assert abs(float(2 * min(gaps)) - c["critical"]) < 1e-9
        assert abs(float(sum(gaps) / 2 - F(1, 3)) - c["two_upper"]) < 1e-9
        assert c["margin"] > 0.014


def test_signed_counter_on_every_occupied_subset():
    _, _, D, _, _ = s.base.chart()
    for c in R["layouts"]:
        r = c["holders"] + [c["station"]]
        prices = []
        for a in [0, 1]:
            for b in [0, 1]:
                prices.append(
                    [-3 * (1 - a), 1, 1, -3 * (1 - b), 1, 1, -3 * a, 1, 1, -3 * b]
                )
        q = np.array(prices)
        for i in range(1, 1024):
            pick = [k for k in range(10) if i >> k & 1]
            x = q[:, pick]
            a = x @ np.linalg.pinv(D[np.array(r)[pick]]).T
            shift = ((x == 0).sum(axis=1) - (x == -3).sum(axis=1)) / 6
            assert min((a * a).sum(axis=1) / 18 + shift) > -1e-10
            if i == 511:
                np.testing.assert_allclose(shift, [-1 / 6, 1 / 6, -1 / 6, 1 / 6])
            if i == 1023:
                assert not np.any(shift)
        u = c["extra_upper"]
        assert F(u["signed"]) == F(1, 6)
        assert abs(u["threshold"] - c["critical"] / 2 + 1 / 6) < 1e-9
        assert abs(u["after_error"] - u["threshold"] + 0.000616) < 1e-9
        assert (u["after_error"] > 0.006084) == (c["station"] == 56)
