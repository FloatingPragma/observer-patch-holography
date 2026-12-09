"""Recover a spherical vacuum mass length from two observers' local clocks."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from model.candidate_laws.interval_echo.openwave.row_27_metric.dust_exterior.forecast import (
    forecast,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.tagged_mass_response.annular_survey.survey import (
    iv,
    report,
    spacing,
)

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
SURVEY = HERE.parent / "annular_survey" / "readings.json"
LENS = LAW.parent / "interval_echo/openwave/row_27_metric/dust_exterior/results.json"
BIN = iv.mpf(1) / 2**20


def ratio(record):
    bounds = []
    for direction in ("forward", "reverse"):
        row = record[direction]
        before, after = spacing(row["emitted_bins"]), spacing(row["received_bins"])
        bounds.append(after / before if direction == "forward" else before / after)
    lo, hi = max(v.a for v in bounds), min(v.b for v in bounds)
    if lo > hi:
        raise ValueError("disjoint reciprocal clock readings")
    return iv.mpf([lo, hi])


def radar(record):
    return spacing(record["radial_bins"]) * BIN / 2


def response(n, k):
    w = (k**2 - 1) / (n**2 - k**2)
    b = n**2 * w
    return 1 / n + (n - 1 / n) * iv.ln(1 + b) / b


def inverse(k, delay):
    if k <= 1 or delay <= 1 / k:
        raise ValueError("unresolved positive-mass exterior branch")
    lo, hi = k, 2 * k
    while response(hi, k).a <= delay:
        hi *= 2
    for _ in range(80):
        mid = (lo + hi) / 2
        value = response(mid, k)
        if value.b < delay:
            lo = mid
        elif value.a > delay:
            hi = mid
        else:
            break
    return iv.mpf([lo.a, hi.b])


def reconstruct(blank, active):
    """Inputs are two half-return times and a reciprocal clock-rate ratio."""
    d0 = radar(blank)
    observed = radar(active) / d0
    k = ratio(active)
    if k.a <= 1 or observed.a <= (1 / k.a).b:
        raise ValueError("clock differences do not resolve the positive branch")
    n = iv.mpf([inverse(k.a, observed.a).a, inverse(k.b, observed.b).b])
    w = (k * k - 1) / (n * n - k * k)
    if w.a <= 0:
        raise ValueError("areal separation unresolved")
    radius = d0 / w
    mu = radius * (1 - 1 / n**2) / 2
    return dict(inner_radius=radius, outer_radius=radius + d0, mass_length=mu)


def masked(row):
    return dict(
        radial_bins=row["radial_bins"],
        **{
            d: {name: row[d][name] for name in ("emitted_bins", "received_bins")}
            for d in ("forward", "reverse")
        },
    )


def compare(value, bounds):
    assert bounds[0] <= value <= bounds[1], (value, bounds)


def experiment():
    survey = json.loads(SURVEY.read_text())
    assert survey["clock_bin"] == 2**-20
    # Use the largest station label on each arm. Angles, input radii, source
    # counts and the held mirror array never enter the clock inversion.
    station = 32

    def station_record(arm):
        (row,) = (s for s in survey["arms"][arm]["records"] if s["station"] == station)
        return masked(row)

    blank = station_record("blank")
    failed_control = False
    try:
        reconstruct(blank, blank)
    except ValueError:
        failed_control = True
    assert failed_control
    lens = json.loads(LENS.read_text())["sources"]
    output = {}
    for arm in ("ordinary", "held"):
        quantities = reconstruct(blank, station_record(arm))
        quantities = {name: report(value) for name, value in quantities.items()}
        # Counts and fixture gain are unmasked only for independent validation.
        fixture_mu = Fraction(lens[arm]["stock"]) / 4
        compare(float(fixture_mu), quantities["mass_length"])
        compare(8, quantities["inner_radius"])
        compare(12.02, quantities["outer_radius"])
        shots = []
        for record in lens[arm]["shots"]:
            projected = forecast(quantities["mass_length"], record["local_sine"])
            for field in ("bending", "delay"):
                compare(record["reading"][field], projected[field])
                assert projected[field][0] > 0
            compare(lens[arm]["clock_ratio_2_to_4"], projected["clock_ratio_2_to_4"])
            shots.append(
                {
                    key: projected[key]
                    for key in ("clock_ratio_2_to_4", "bending", "delay")
                }
            )
        output[arm] = dict(
            **quantities,
            fixture_mass_length=str(fixture_mu),
            held_mirror_forecasts=shots,
        )
    # A frozen or swapped mass must fail the first independent angular reading.
    assert (
        output["ordinary"]["held_mirror_forecasts"][0]["bending"][1]
        < lens["held"]["shots"][0]["reading"]["bending"]
    )
    return dict(
        station=station,
        inputs={f.name: sha256(f.read_bytes()).hexdigest() for f in (SURVEY, LENS)},
        blank_rejected_as_positive_source=failed_control,
        arms=output,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = experiment()
    if args.verify:
        assert result == json.loads((HERE / "result.json").read_text())
        print("Clock inversion and four held optical predictions verified.")
    else:
        print(json.dumps(result, indent=2))
