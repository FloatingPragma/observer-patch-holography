"""Offline angle/volume roots, independent native clocks, and held entropy on the split rims."""

import math
from checks import (
    Band,
    calibration,
    coeff_map,
    digest,
    discard,
    distribution,
    dot,
    mean_reduction,
    profile_bound,
    read,
    word_interval,
    walsh,
)
from ring_mesh import body, expanded
from shape import material
from curvature import det


class BoundedTrig:
    pi = Band(math.pi - 2e-15, math.pi + 2e-15)

    @staticmethod
    def circular(f, x):
        m = x.mid()
        r = (x.high - x.low) / 2 + 2e-14
        return Band(f(m) - r, f(m) + r)

    @staticmethod
    def sin(x):
        return BoundedTrig.circular(math.sin, x)

    @staticmethod
    def cos(x):
        return BoundedTrig.circular(math.cos, x)

    @staticmethod
    def sqrt(x):
        return x**0.5

    @staticmethod
    def atan2(y, x):
        assert min(y.low, x.low) > 0
        return Band(
            math.atan2(y.low, x.high) - 2e-14, math.atan2(y.high, x.low) + 2e-14
        )


def clocks(raw, group, shots):
    out = []
    for k in range(5):
        r = [v for v, j in zip(raw, group, strict=True) if j == k]
        N = shots * len(r)
        w = mean_reduction(1, N)
        sides = []
        for code in (0, 1):
            nums = [p["signs"][code] for p in r]
            assert all(sum(v) == shots for v in nums)
            yes = sum(v[1] + v[3] + v[5] for v in nums) / N
            tick = sum(p["ticks"][code] for p in r) / N
            assert abs(yes - (8 / 27 if code else 4 / 9)) <= w and abs(tick - 0.5) <= w
            sides.append(Band(tick - w, tick + w) / Band(yes - w, yes + w))
        assert all(sum(p["pair"]) == shots for p in r)
        s = sum(p["pair"][0] + p["pair"][3] for p in r) / N
        out.append(sides[0] + Band(s - w, s + w) * (sides[1] - sides[0]))
    return out


def check():
    x = read("ordinary.json.gz")
    f = read("ring_forecast.json")
    h = read("ring_held.json.gz")
    orig = read("forecast.json")
    assert (
        digest("RING_DESIGN.md") == f["design"]
        and digest("ring_forecast.json") == h["forecast"]
    )
    assert f["ordinary_forecast"] == digest("forecast.json") and len(h["rows"]) == 8
    core = tuple(map(float, material("ordinary")[0]))
    ref, J = body(math, expanded(core, 0))
    reduced = [[j[0], j[1], sum(j[2:])] for j in J]
    assert abs(det(*reduced) - f["jacobian_determinant"]) < 1e-12
    assert all(abs(dot(row, f["tangent"])) < 3e-13 for row in J)
    for n in (11, 12):
        ind, masks, X = coeff_map(n, x["edges"])
        org = x["rows"][n - 11]
        e = [x["edges"][i] for i in ind]
        pri, emp, rad, drad = calibration(
            org, n, e, masks, X, orig["models"][n - 11], ind
        )
        refcounts = org["reported"] if n == 12 else discard(org["reported"], 4)
        s0, err0, _ = word_interval(refcounts, pri)
        pred = orig["models"][n - 11]
        baseline = pred["forecasts"][0]
        old = moments(expanded(core, 0), ind, f["group"])
        unorm = profile_bound(pri, emp, X, [0.0] * len(e), baseline["tilt"], rad)
        pressure = f["pressures"][n - 11]["force"]
        slope = dot(pressure, f["tangent"])
        w = (
            drad
            * math.sqrt(sum(f["tangent"][f["group"][i]] ** 2 for i in ind))
            / (9 / 32)
            + 2e-9
        )
        assert (
            abs(slope - f["pressures"][n - 11]["derivative"]) < 1e-14 and slope + w < 0
        )
        print("Split rings", n, "ordinary three-invariant tangent", slope, "width", w)
        samples = {}
        for row, case in zip(h["rows"], f["rows"], strict=True):
            if n != row["n"]:
                continue
            t = row["t"]
            L = case["lengths"]
            assert case["t"] == t and row["wrong"] == 0
            target, J1 = body(math, L, certify=True)
            assert max(abs(v - y) for v, y in zip(target, ref, strict=True)) < 2e-12
            root, rat = f["roots"][str(t)]
            assert (
                rat < 1e-12
                and max(
                    abs(v - y)
                    for v, y in zip(expanded(list(map(float, root)), t), L, strict=True)
                )
                < 1e-14
            )
            Lhat = clocks(row["banks"], f["group"], h["offers"])
            abc, _ = body(BoundedTrig, Lhat)
            assert all(b.covers(z) for b, z in zip(Lhat, L, strict=True)) and all(
                b.covers(y) for b, y in zip(abc, ref, strict=True)
            )
            mu = moments(L, ind, f["group"])
            q, z = distribution(row["weights"], X)
            qs = walsh(q)
            moment_error = (
                max(abs(qs[mask] - u) for mask, u in zip(masks, mu, strict=True))
                + 2e-14
            )
            assert (
                moment_error * sum(map(abs, row["weights"]))
                + len(e) * moment_error**2 / (len(q) * min(q))
                < 1e-11
            )
            c = row["reported"] if n == 12 else discard(row["reported"], 4)
            obs, interval, _ = word_interval(c, q)
            observed = obs - s0
            difference = interval - err0
            dm = [v - y for v, y in zip(mu, old, strict=True)]
            work = -dot(pred["ordinary_inferred_weights"], dm)
            tilted, logz = distribution(case["tilt"], X, emp)
            sc = walsh(tilted)
            assert max(abs(sc[m] - v) for m, v in zip(masks, mu, strict=True)) < 2e-12
            forward = (
                work
                + logz
                - dot(case["tilt"], mu)
                - baseline["tilted_log_normalization"]
                + dot(baseline["tilt"], old)
            )
            exact = -sum(p * math.log(p) for p in q) + sum(p * math.log(p) for p in pri)
            vstar = [v - y for v, y in zip(row["weights"], org["force"], strict=True)]
            err = (
                drad * math.hypot(*dm)
                + unorm
                + profile_bound(pri, emp, X, vstar, case["tilt"], rad)
                + 2e-11
            )
            assert (
                abs(forward - case["predicted_entropy"]) < 2e-12
                and abs(forward - exact) < err
                and difference.covers(exact)
            )
            assert difference.high < 0 if t > 0 else difference.low > 0
            samples[t] = interval
            print(
                "Split rings held",
                n,
                t,
                "forecast",
                forward,
                "width",
                err,
                "observed",
                observed,
                "99%",
                difference.pair(),
            )
        floor = (samples[-1 / 256] - samples[1 / 256]).low / 2
        assert floor > 0
        print("Every function of A,V,C has at least this endpoint error", n, floor)


def moments(L, ind, groups):
    values = [(length - 45 / 32) / (9 / 32) for length in L]
    return [values[groups[i]] for i in ind]


if __name__ == "__main__":
    check()
