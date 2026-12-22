"""Finite proper-time screen readings of the matter and vacuum in one LTB body."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
import math

import mpmath as mp

from . import geometry

HERE = geometry.HERE
TICK = Q(1, 2**66)
H = Q(1, 16)
CAL_CAP = Q(3, 5)
COEFFICIENTS = (-1, 16, -30, 16, -1)


def precise(q):
    q = Q(q)
    return mp.mpf(q.numerator) / q.denominator


def native_masses(row):
    scales = list(map(Q, row["caps"]))
    out = {}
    for mount, arms in row["arms"].items():
        out[mount] = {}
        for arm, bank in arms.items():
            out[mount][arm] = [
                c * (32 * hist[1] / Q(33) + hist[2] + hist[3]) / (sum(hist) * 4 * 195)
                for hist, c in zip(bank["energy_counts"], scales, strict=True)
            ]
    return out


def native_uncertainty(source, row, masses):
    def shot_width(count):
        return math.sqrt(
            math.log(2 * source["comparison_budget"] / (1 - source["confidence"]))
            / (2 * count)
        )

    # A four-word probability error has zero sum. Centring the energy at
    # its midrange costs at most twice the per-word probability error.
    widths = [
        (
            cap * shot_width(source["meter_shots"])
            + 2 * (max(words) - min(words)) * shot_width(source["source_shots"])
            + 1e-8
        )
        / (4 * 195)
        for cap, words in zip(
            row["caps"], zip(*row["word_energy"], strict=True), strict=True
        )
    ]
    # For marginal binding V(<x,t) is proportional to (x^1.5-1.5*t*sqrt(2*mu))^2.
    # At x=15 and t=1/2 the regular solution decreases with enclosed mass.
    mass = {arm: float(sum(weights[:2])) for arm, weights in masses["reversed"].items()}
    width = sum(widths[:2])

    def volume(mu):
        return (15**1.5 - 0.75 * math.sqrt(2 * mu)) ** 2

    bounds = [
        100
        * (volume(mass["sparse"] + s * width) / volume(mass["dense"] - s * width) - 1)
        for s in (1, -1)
    ]
    assert bounds[0] < bounds[1] < 0
    return dict(mass_length_halfwidths=widths, reversed_volume_change_percent=bounds)


def boundary(x, t, mu):
    raw = []
    with mp.workdps(65):
        for offset in (-H, -H / 2, Q(0), H / 2, H):
            tau = precise(t + offset)
            radius = (
                mp.power(
                    mp.power(x, mp.mpf("1.5"))
                    - mp.mpf("1.5") * mp.sqrt(2 * precise(mu)) * tau,
                    mp.mpf(2) / 3,
                )
                if x
                else mp.mpf(0)
            )
            raw.append(int(mp.nint(radius / precise(TICK))))
    return raw


def inference(x, t, raw):
    if not x:
        assert raw == [0] * 5
        return [0.0, 0.0]
    assert x >= 4
    # Taylor's theorem for the five samples gives h^4/864 times the
    # maximum sixth derivative. The bound uses only the common mass cap.
    tc = 2 * x**1.5 / (3 * math.sqrt(2 * float(CAL_CAP)))
    factor = abs(math.prod(float(Q(2, 3) - j) for j in range(6)))
    max_derivative = x * factor / tc**6 * (1 - (float(t + H)) / tc) ** (-16 / 3)
    er = float(H**4) / 864 * max_derivative + float(32 * TICK / (3 * H**2))
    accel = float(
        sum(c * v for c, v in zip(COEFFICIENTS, raw, strict=True)) * TICK / (3 * H**2)
    )
    radius = float(raw[2] * TICK)
    terms = [
        -((radius + z * float(TICK)) ** 2) * (accel + w * er)
        for w in (-1, 1)
        for z in (-1, 1)
    ]
    # Propagate binary64 evaluation of the interval endpoints outwards.
    return [max(0, min(terms) - 2e-13), max(0, max(terms) + 2e-13)]


def capture(weights, t):
    edges = {0: Q(0), 4: weights[0]}
    for j in range(1, len(weights)):
        edges[10 * j + 3] = sum(weights[:j])
        edges[10 * j + 5] = sum(weights[: j + 1])
    rows = {}
    for x, m in edges.items():
        counts = boundary(x, t, m)
        inferred = inference(x, t, counts)
        assert inferred[0] <= m <= inferred[1]
        rows[str(x)] = dict(radius_ticks=counts, mass_interval=inferred)
    layers = []
    vacuum = []
    locations = sorted(edges)
    for i, (a, b) in enumerate(zip(locations, locations[1:])):
        low, high = rows[str(a)], rows[str(b)]
        dm = [
            high["mass_interval"][0] - low["mass_interval"][1],
            high["mass_interval"][1] - low["mass_interval"][0],
        ]
        volume_factor = float(
            3 / (TICK**3 * (high["radius_ticks"][2] ** 3 - low["radius_ticks"][2] ** 3))
        )
        storage = edges[b] - edges[a]
        assert dm[0] <= storage <= dm[1]
        entry = dict(
            radii=[a, b],
            calorimeter_mass=str(storage),
            measured_mass_interval=dm,
            geometric_ricci_average_interval=[v * volume_factor for v in dm],
        )
        (layers if i % 2 == 0 else vacuum).append(entry)
    return dict(time=str(t), screens=rows, layers=layers, vacuum=vacuum)


def run(write):
    p = HERE / "transport.json"
    g = HERE / "geometry.json"
    source = json.loads(p.read_bytes())
    native = source["panels"]["80/8"]["readings"]["12"]
    masses = native_masses(native)
    arms = {}
    for mount, prep in masses.items():
        arms[mount] = {
            arm: [capture(weights, t) for t in (Q(0), Q(1, 2))]
            for arm, weights in prep.items()
        }
    geo = json.loads(g.read_bytes())
    area_changes = {}
    for mount, prep in geo["arms"].items():
        changes = []
        for s, d in zip(prep["sparse"], prep["dense"], strict=True):
            rs, rd = [
                v["raw"]["release_radius_ticks"][0] * Q(geo["tick"]) for v in (s, d)
            ]
            changes.append(float(rs**2 - rd**2))
        area_changes[mount] = changes
    control = []
    for actual, changed in zip(
        arms["reversed"]["sparse"], arms["reversed"]["dense"], strict=True
    ):
        control.append(
            [
                r["radii"]
                for r, d in zip(actual["layers"], changed["layers"], strict=True)
                if not d["measured_mass_interval"][0]
                <= Q(r["calorimeter_mass"])
                <= d["measured_mass_interval"][1]
            ]
        )
    result = dict(
        input_sha256={q.name: sha256(q.read_bytes()).hexdigest() for q in (p, g)},
        tick=str(TICK),
        half_span=str(H),
        mass_cap=str(CAL_CAP),
        population_uncertainty=native_uncertainty(source, native, masses),
        arms=arms,
        dense_geometry_rejected_layers=control,
        release_area_change_over_4pi=area_changes,
    )
    dest = HERE / "focusing.json"
    if write:
        dest.write_text(json.dumps(result, indent=1) + "\n")
    else:
        assert result == json.loads(dest.read_text())
    print(
        "Resolved positive shells:",
        [
            [sum(z["measured_mass_interval"][0] > 0 for z in x["layers"]) for x in rows]
            for a in arms.values()
            for rows in a.values()
        ],
    )
    print(
        "Changed-density control:",
        control,
        "reversed outer release area / 4pi:",
        area_changes["reversed"][-1],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    run(p.parse_args().write)
