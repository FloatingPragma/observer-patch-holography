"""Null and material screen records of a pressureful spherical continuation."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import prod

import mpmath as mp
from mpmath.ctx_iv import MPIntervalContext

from . import analyze

HERE = analyze.HERE
TICK = Q(1, 2**48)
SPAN = Q(1, 256)


def exact(x):
    q = Q(x)
    return mp.mpf(q.numerator) / q.denominator


def at_label(N, E, q):
    a, b = Q(0), Q(0)
    for x, y in zip(N, E, strict=True):
        if x >= q:
            assert x > a and y >= b
            return b + (y - b) * (q - a) / (x - a)
        a, b = x, y
    raise ValueError("tracer label exceeds the enrolled stock")


def native_mass(panel, n, bank, q, boundary_weight):
    raw = bank["selected_double"]
    N = []
    E = []
    forecast = []
    number = bonds = 0
    for i, (s, C, w, odd, energy) in enumerate(
        zip(raw, panel["cap"], panel["seams"], bank["odd"], bank["energy"], strict=True)
    ):
        number += sum(map(sum, s))
        bonds += sum(s[1])
        inward = sum(b[0] for b in raw[i + 1]) if i + 1 < len(raw) else 0
        outward = sum(b[2] for b in s)
        surface = 32 * Q(inward - outward, n)
        N.append(2 * Q(number, n))
        E.append(Q(C) * energy / n - boundary_weight * surface)
        forecast.append(
            192 * N[-1]
            - 64 * Q(bonds, n)
            + Q(w) * odd / n
            + (1 - boundary_weight) * surface
        )
    return [at_label(N, x, q) / 780 for x in (E, forecast)]


def population_mass(panel, source, matched, bank, q, weight):
    n = matched["shots"]

    def limits(k):
        return analyze.probability(
            k, n, source["comparison_budget"], source["family_error"]
        )

    rows = analyze.profiles(panel, bank, n, limits, 0)
    previous_N = (0.0, 0.0)
    previous_E = [(0.0, 0.0), (0.0, 0.0)]
    for row in rows:
        N = row["N"]
        E = [
            analyze.sub(row["E"], analyze.times(weight, row["surface"])),
            analyze.add(
                analyze.times(192, N),
                analyze.times(-64, row["B"]),
                row["K"],
                analyze.times(1 - weight, row["surface"]),
            ),
        ]
        if previous_N[1] < q < N[0]:
            fractions = [
                (float(q) - low_value) / (u - low_value)
                for low_value, u in zip(previous_N, N, strict=True)
            ]
            bounds = []
            for low, high in zip(previous_E, E, strict=True):
                values = [
                    ((1 - f) * low_value + f * u) / 780
                    for low_value in low
                    for u in high
                    for f in fractions
                ]
                bounds.append((min(values) - 1e-13, max(values) + 1e-13))
            return bounds
        previous_N, previous_E = N, E
    raise ValueError("count uncertainty crosses the interpolation boundary")


def infer(raw):
    def endpoints(x):
        return (x - TICK, x + TICK)

    def velocity(values):
        a, _, b = map(lambda k: k * TICK, values)
        v = (b - a) / (2 * SPAN)
        # For the null paths |r'''| < 1/100, with the same bound on the screen.
        delta = SPAN**2 / 600 + TICK / SPAN
        return (v - delta, v + delta)

    radius = endpoints(TICK * raw["screen"][1])
    plus, minus = velocity(raw["outgoing"]), velocity(raw["incoming"])
    optical = [r * (1 + u * v) for r in radius for u in plus for v in minus]
    v = velocity(raw["screen"])
    a, b, c = map(lambda k: k * TICK, raw["screen"])
    accel = (a - 2 * b + c) / SPAN**2
    delta = SPAN**2 / 1200 + 4 * TICK / SPAN**2
    assert v[1] < 0 and radius[0] > 0
    # The pressure is monotone in radius on this narrow rectangle.
    assert all(
        g * r + s * s > 0
        for g in (accel - delta, accel + delta)
        for r in radius
        for s in v
    )
    pressure = [
        -(g / r + s * s / (2 * r * r))
        for r in radius
        for s in v
        for g in (accel - delta, accel + delta)
    ]
    return dict(
        twice_optical_mass=list(map(float, (min(optical), max(optical)))),
        four_pi_G_pressure=list(map(float, (min(pressure), max(pressure)))),
    )


def cylinder(mu0, mu1, T):
    a0 = 20
    y0 = mp.power(a0, mp.mpf("1.5"))
    c0, c1 = mp.sqrt(exact(mu0)), mp.sqrt(exact(mu1))
    end = exact(T)
    slope = (c1 - c0) / end
    k = 3 * mp.sqrt(2) / 2

    def y(t):
        return y0 - k * (c0 * t + slope * t * t / 2)

    def a(t):
        return y(t) ** (mp.mpf(2) / 3)

    # All readouts use the collapsing regular branch. These estimates cover
    # the quadrature paths and both endpoints of every finite stencil.
    h = exact(SPAN)
    assert c1 >= c0 > 0 and a(-h) < 21 and a(end + h) > 16
    assert (
        min(y(-h), y(end + h)) > 70
        and max(abs(k * (c0 - slope * h)), abs(k * (c1 + slope * h))) < 2
    )
    assert abs(k * slope) < mp.mpf("0.05") and c0 - slope * h > 0 and c1 + slope * h > 0
    H = (mp.mpf(2) / 3) * 2 / 70
    H1 = (mp.mpf(2) / 3) * (mp.mpf(".05") / 70 + (mp.mpf(2) / 70) ** 2)
    H2 = (mp.mpf(2) / 3) * (3 * 2 * mp.mpf(".05") / 70**2 + 2 * (mp.mpf(2) / 70) ** 3)
    assert (
        H2 * 22 + 2 * H1 * 1.5 + H * 0.06 < mp.mpf(".01") and H1 * 22 + H * 1.5 < 0.06
    )

    def f(m):
        return abs(
            prod(mp.mpf(2) / 3 - i for i in range(m)) * 70 ** (mp.mpf(2) / 3 - m)
        )

    assert f(4) * 16 + 6 * f(3) * 4 * 0.05 + 3 * f(2) * 0.05**2 < mp.mpf(".01")

    def inv(m):
        return abs(
            prod(-mp.mpf(2) / 3 - i for i in range(m)) * 70 ** (-mp.mpf(2) / 3 - m)
        )

    assert inv(4) * 16 + 6 * inv(3) * 4 * 0.05 + 3 * inv(2) * 0.05**2 < mp.mpf(".01")
    iv = MPIntervalContext()
    iv.dps = 50

    def ivq(rational):
        q = Q(rational)
        return iv.mpf(q.numerator) / q.denominator

    root0, root1 = (iv.sqrt(ivq(m)) for m in (mu0, mu1))
    iv_slope = (root1 - root0) / ivq(T)

    def radius_interval(time):
        arg = iv.sqrt(a0**3) - 3 * iv.sqrt(2) / 2 * time * (root0 + iv_slope * time / 2)
        return arg ** ivq(Q(2, 3))

    rows = []
    for centre in (Q(0), T / 2, T):
        t, it = exact(centre), ivq(centre)

        def ticks(value):
            return int(mp.nint(value / exact(TICK)))

        raw = {k: [] for k in ("incoming", "outgoing", "screen")}
        for offset in (-SPAN, Q(0), SPAN):
            dt, step = exact(offset), ivq(offset)
            s = t + dt
            # A radial null ray obeys dx/dt = ±1/a, crossing x=1 at t.
            distance = mp.quad(lambda u: 1 / a(u), [t, s]) if dt else 0
            raw["outgoing"].append(ticks(a(s) * (1 + distance)))
            raw["incoming"].append(ticks(a(s) * (1 - distance)))
            raw["screen"].append(ticks(a(s)))
            # Independent Simpson enclosure for the null flight. Its absolute
            # integration error is at most |dt|^5 max |(1/a)''''| / 2880.
            radius = radius_interval(it + step)
            estimate = (
                step
                * (
                    1 / radius_interval(it)
                    + 4 / radius_interval(it + step / 2)
                    + 1 / radius
                )
                / 6
            )
            error = ivq(abs(offset) ** 5 / 288000)
            integral = estimate + iv.mpf([-1, 1]) * error
            for name, sign in (("outgoing", 1), ("incoming", -1), ("screen", 0)):
                predicted = radius * (1 + sign * integral)
                observed = ivq(raw[name][-1] * TICK)
                assert observed - ivq(TICK) < predicted and predicted < observed + ivq(
                    TICK
                )
        obs = infer(raw)
        mu = (c0 + slope * t) ** 2
        speed = -mp.sqrt(2 * mu / a(t))
        pressure = -2 * slope * (c0 + slope * t) / (a(t) ** 2 * speed)
        for key, ref in (
            ("twice_optical_mass", 2 * mu),
            ("four_pi_G_pressure", pressure),
        ):
            assert obs[key][0] <= ref <= obs[key][1], (key, ref, obs[key])
        rows.append(
            dict(
                raw=raw,
                interval=obs,
                source_twice_mass=float(2 * mu),
                source_four_pi_G_pressure=float(pressure),
            )
        )
    lo, hi = analyze.sub(
        rows[-1]["interval"]["twice_optical_mass"],
        rows[0]["interval"]["twice_optical_mass"],
    )
    return dict(
        initial_radius=a0,
        duration=str(T),
        endpoint_mass=[str(mu0), str(mu1)],
        readings=rows,
        optical_change=[lo, hi],
    )


def run():
    paths = [HERE / n for n in ("records.json", "matched.json", "analysis.json")]
    source, matched, analysis = [json.loads(p.read_bytes()) for p in paths]
    board = source["panels"]["80/8"]
    n = matched["shots"]
    result = {}
    with mp.workdps(55):
        ordinary = cylinder(Q(1, 4), Q(1, 4), Q(5))
        for q, record in analysis["matched"].items():
            early = matched["measurements"][f"{q}/0/1"]
            late = matched["measurements"][f"{q}/1/0"]
            T = Q(late["tick"] - early["tick"], matched["time_denominator"])
            for w in (0, 1):
                a, b = [
                    native_mass(board, n, r["arms"]["reversed/sparse"], Q(q), w)
                    for r in (early, late)
                ]
                geo = cylinder(a[0], b[0], T)
                control = cylinder(a[0], a[0], T)
                prediction = 2 * float(b[1] - a[1])
                lo, hi = [
                    population_mass(
                        board, source, matched, r["arms"]["reversed/sparse"], Q(q), w
                    )
                    for r in (early, late)
                ]
                population = [
                    list(analyze.times(2, analyze.sub(b, a)))
                    for a, b in zip(lo, hi, strict=True)
                ]
                lower = (
                    record["lower_optical_mass_change"]
                    if w == 0
                    else record["lower_optical_mass_change_all_boundary_weights"]
                )
                assert (
                    geo["optical_change"][0] > lower
                    and control["optical_change"][0]
                    <= 0
                    <= control["optical_change"][1]
                )
                assert all(
                    box[0] > 0 and analyze.overlap(box, geo["optical_change"])
                    for box in population
                )
                result[f"{q}/{w}"] = dict(
                    geometry=geo,
                    constant_mass_control=control,
                    independent_component_prediction=prediction,
                    direct_and_component_population_intervals=population,
                    interpolated_prediction_difference=prediction
                    - sum(geo["optical_change"]) / 2,
                    interpolation_free_lower=lower,
                )
    return dict(
        input_sha256={p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        tick=str(TICK),
        span=str(SPAN),
        ordinary=ordinary,
        cases=result,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    output = run()
    path = HERE / "optics.json"
    if args.write:
        path.write_text(json.dumps(output, indent=1) + "\n")
    else:
        assert output == json.loads(path.read_bytes())
    for k, v in output["cases"].items():
        print(
            k,
            v["geometry"]["optical_change"],
            v["geometry"]["readings"][1]["interval"]["four_pi_G_pressure"],
        )
