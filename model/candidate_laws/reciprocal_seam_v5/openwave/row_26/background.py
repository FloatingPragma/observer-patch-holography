"""Three-cut contrast from the registered enclosing banks. All tests run in this file."""

import json
from math import asin, sqrt
from pathlib import Path

HERE = Path(__file__).parent
RADII = (3 / 4, 7 / 8, 15 / 16)


def z(x):
    return sqrt(1 - x * x)


def moment(x):
    return 1.5 * (asin(x) - x * z(x))


def ball(x):
    return x**3 - z(x) * moment(x)


def contrast(values):
    """Outer interpolation minus middle, then the extrapolated intercept."""
    a, b, c = map(z, RADII)
    l, m, h = values
    return ((b - c) * l + (a - b) * h) / (a - c) - m, (a * h - c * l) / (a - c)


def shell(x):
    return tuple(max(0, 1 - z(r) / z(x)) for r in RADII)


def report():
    data = json.loads((HERE / "enclosing.json").read_bytes())
    assert tuple(s["R"] for s in data["stations"]) == RADII
    n = data["per_route"]
    step = 1 / 16
    assert n == 2**27
    gap, gain = contrast([ball(r) for r in RADII])
    errors = data["errors"]
    assert errors["failure"] < 2.1e-8

    def error(stat):
        return sum(errors[k][stat] for k in ("active", "calibration"))

    def interval(x, e, f):
        return [(x - e) / f, (x + e) / f]

    results = {}
    for mode in ("transfer", "load"):
        price = data["prices"][mode]
        lo, hi = [sum(b["odd"] for b in bank) for bank in price["runs"]]
        mass = (hi - lo) / (n * step)
        assert mass == price["total"]
        for reader in ("clock", "offset"):
            y = []
            for s in data["stations"]:
                a, b = [bank["public"][2] for bank in s[mode][reader]["banks"]]
                y.append(s["R"] * (a - b) / (4 * n * step))
            d, i = contrast(y)
            results[mode + "_" + reader] = {
                "cuts": interval(d, error("residual"), gap),
                "odd_and_outer": interval(
                    i - mass, error("intercept") + price["half_width"], gain
                ),
                "positive_band_cap": (d + error("residual")) / 0.1,
            }
    return results


def test_intervals():
    data = report()
    for name, res in data.items():
        a, b = res["cuts"]
        lo, hi = res["odd_and_outer"]
        assert -0.32 < a < 0 < b < 0.32
        if name == "load_offset":
            assert b < 0.3153 and lo > 0.3188
        else:
            assert -0.051 < lo < 0 < hi < 0.051
    assert data["load_clock"]["positive_band_cap"] < 0.092
    assert data["transfer_clock"]["positive_band_cap"] < 0.098


def test_kernel_and_controls():
    from flint import arb, ctx

    with ctx.workprec(160):
        a, b, c = (arb(x) for x in RADII)

        def n(x):
            return (1 - x * x).sqrt()

        def h(x):
            return x**3 - n(x) * 3 * (x.asin() - x * n(x)) / 2

        w = (n(b) - n(c)) / (n(a) - n(c))
        assert w * (n(a) / n(arb(27) / 32) - 1) > 0.1
        assert (1 - w) * (1 - n(c) / n(arb(29) / 32)) > 0.1
        assert arb(".03128668") < w * h(a) + (1 - w) * h(c) - h(b) < arb(".03128669")
        assert (
            arb(".67871726")
            < (n(a) * h(c) - n(c) * h(a)) / (n(a) - n(c))
            < arb(".67871727")
        )

    # Three positive jumps replace uniform density, preserving all six moments.
    atoms = []
    for u, v in zip((0, *RADII[:-1]), RADII, strict=True):
        mass = v**3 - u**3
        x = sqrt(1 - (mass / (moment(v) - moment(u))) ** 2)
        assert u < x < v
        atoms.append((x, mass))

    def concentrated(t):
        return sum(m for x, m in atoms if x < t)

    def release(r, enclosed):
        # -f'/2 on the additional-lapse-free branch. Delta f = -2 m(t)/t.
        step = 2**-16
        return (enclosed(r + step) / (r + step) - enclosed(r - step) / (r - step)) / (
            2 * step
        )

    for i, r in enumerate(RADII):
        assert concentrated(r) == r**3
        assert abs(sum(m * shell(x)[i] for x, m in atoms) - ball(r)) < 1e-13
        assert abs(release(r, concentrated) + r) < 1e-8
        assert abs(release(r, lambda x: x**3) - 2 * r) < 1e-8

    # A signed redistribution strictly inside one gap can even vanish at all cuts.
    sites = (0.77, 0.8, 0.85)
    l, m, h = (1 / z(x) for x in sites)
    weights = (h - m, l - h, m - l)
    assert abs(sum(weights)) < 1e-14
    for i in range(3):
        assert (
            abs(sum(w * shell(x)[i] for x, w in zip(sites, weights, strict=True)))
            < 1e-14
        )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
