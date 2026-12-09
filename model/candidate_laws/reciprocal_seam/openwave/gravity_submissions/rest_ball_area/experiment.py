"""Bound a source-centred, equal-volume rest ball from the dust clock tape."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
DUST = HERE.parents[3] / "interval_echo_published_records" / "spherical_dust"
PINS = {
    "null_beam.json": "8c363674a33058af6863c976085eaa51e223cb1c3a6d7bb8f11dd2901d31409b",
    "results.json": "91d6b7b049112484b243f9ccedf0a97194e1105547eb6dc74e5610a57f032bbe",
}
PI = (Q("3.14159265358979323846264338327950288"),
      Q("3.14159265358979323846264338327950289"))


def input_tape(name):
    raw = (DUST / name).read_bytes()
    if sha256(raw).hexdigest() != PINS[name]:
        raise ValueError(f"Unexpected source tape: {name}")
    return json.loads(raw)


def collapse_interval(acquisition):
    tick = Q(acquisition["clock_unit"])
    before, centre, after, hold = [tick * n for n in acquisition["clock_calibration"]]
    if abs(centre) > tick / 2:
        raise ValueError("Clock origin outside its bin")
    h = -16 * (before - 2 * centre + after)
    lo, hi = max(Q(0), h - 32 * tick), h + 32 * tick
    if not 0 <= lo <= hi <= Q(11, 20):
        raise ValueError("Clock marks leave the registered collapsing family")

    # The proper time at held conformal phase 1/2 decreases in h on this domain.
    def held_clock(rate):
        return Q(1, 2) - rate / 8 + rate**2 / 96

    if held_clock(lo) < hold - tick / 2 or held_clock(hi) > hold + tick / 2:
        raise ValueError("Held clock disagrees with the independently dated family")
    return lo, hi


def comparison_radius(kell2, upper_volume):
    """Bracket D/ell by a rational bisection of the space-form volume."""
    terms = []
    coefficient = Q(1)
    for n in range(10):
        terms.append(3 * coefficient / (2*n + 3))
        coefficient *= Q(2*n + 1, 2*n + 2)
    lower, upper = Q(0), Q(1)
    for _ in range(75):
        y = (lower + upper) / 2
        z = kell2 * y*y
        if not 0 <= z < 1:
            raise ValueError("Areal coordinate left its first increasing branch")
        total = 3 * coefficient / (23 * (1-z)) if upper_volume else Q(0)
        for term in reversed(terms):
            total = term + z * total
        if y**3 * total < 1:
            lower = y
        else:
            upper = y
    return lower, upper


def area_bounds(h, ell):
    hlo, hhi = h
    angle = 2*hhi*ell
    c = 1 - angle**2 / 2
    # The recovery interval contains the target volume, precedes the first
    # turning point of the area radius and stays within the material body.
    if not (angle < Q(1, 4) and c > angle**2 and 8*c**4 > 1 and (2*ell)**2 < c):
        raise ValueError("No local interior ball certificate on this aperture")
    kmin = hlo**2
    kmax = hhi**2 * (3 - c**2) / (2*c**5)
    left = comparison_radius(kmax*ell**2, True)[0]
    right = comparison_radius(kmin*ell**2, False)[1]
    # A / (4 pi ell^2) = y^2. Normalize the contrast to keep small signals readable.
    return (left**2 - 1) / ell**2, (right**2 - 1) / ell**2


def shell_count(acquisition):
    # Both arms use the same two labelled shells. Each enclosed counter
    # rounds down independently, so their difference needs a one-count margin.
    lower = upper = Q(0)
    for bank, inner, outer in acquisition["shell_mass_tickets"][:acquisition["metered_stocks"]]:
        lower += Q(max(0, outer-inner-1), bank)
        upper += Q(outer-inner+1, bank)
    return lower, upper


def source_rate(ordinary_clocks, ordinary_count, comparison_count):
    scale = 10**22
    def root_lower(q):
        return isqrt((scale**2*q).__floor__())
    lo = ordinary_clocks[0]**2 * comparison_count[0] / ordinary_count[1]
    hi = ordinary_clocks[1]**2 * comparison_count[1] / ordinary_count[0]
    return Q(root_lower(lo), scale), Q(root_lower(hi)+1, scale)


def outwards(interval, places):
    scale = 10**places
    a, b = interval
    return [float((a*scale).__floor__() / scale), float((b*scale).__ceil__() / scale)]


def run():
    clocks = input_tape("null_beam.json")["stocks"]
    rods = input_tape("results.json")["ball_surveys"]
    radii = [8, 512, 2048, 8192]
    ordinary = clocks["ordinary"]["128"]["acquisition"]
    ordinary_clocks, ordinary_count = collapse_interval(ordinary), shell_count(ordinary)
    arms = {}
    for name, acquisitions in clocks.items():
        tape = acquisitions["128"]["acquisition"]
        h = collapse_interval(tape)
        # Only the ordinary clock and this arm's material counters enter this
        # forecast. The held clocks, held rods, source labels and gamma do not.
        forecast = area_bounds(source_rate(ordinary_clocks, ordinary_count, shell_count(tape)), Q(1, 8))
        rows = {}
        for n in radii:
            band = area_bounds(h, Q(1, n))
            row = {"area_contrast_over_4pi_ell4": outwards(band, 12)}
            if n != 8:
                rod, = [v for v in rods[name] if v["inverse_radius"] == n]
                rest, = [v for v in rod["observers"] if v["frame"] == "rest"]
                # Compare reported rod values on their printed precision. These
                # values do not enter either the clock reduction or its enclosure.
                estimate = Q(str(rest["area_over_r4"]))
                piterms = sorted(estimate / (4*p) for p in PI)
                if not (band[0] <= piterms[0] <= piterms[1] <= band[1]):
                    raise ValueError(f"Held rod report misses prediction: {name}, {n}")
                row["held_rod_contrast_over_ell4"] = float(estimate)
            rows[str(n)] = row
        measured = area_bounds(h, Q(1, 8))
        compatible = max(measured[0], forecast[0]) <= min(measured[1], forecast[1])
        if compatible != (name in ("blank", "ordinary", "held")):
            raise ValueError(f"Enclosed-source prediction or control failed: {name}")
        arms[name] = {"clock_h": outwards(h, 12), "radii": rows,
                      "area_from_ordinary_clock_and_source_count_at_1_8": outwards(forecast, 12),
                      "source_prediction_overlaps_clock_survey": compatible}
    panel = {n: a["radii"]["8"]["area_contrast_over_4pi_ell4"] for n, a in arms.items()}
    if not (panel["held"][1] < panel["half_collar_force"][0]
            and panel["half_collar_force"][1] < panel["ordinary"][0]
            and panel["ordinary"][1] < panel["blank"][0]
            and panel["blind_collar_work"] == panel["held"]):
        raise ValueError("Clock geometry fails the altered force or blind matter control")
    return {"geometry": "homogeneous spherical dust, comoving central event at a=1",
            "input_sha256": PINS, "arms": arms}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        if result != json.loads((HERE / "result.json").read_bytes()):
            raise ValueError("Retained radius bounds changed")
        print("Verified four fixed volumes on five arms, including fifteen independent rod reports.")
    else:
        print(json.dumps(result, indent=2))
