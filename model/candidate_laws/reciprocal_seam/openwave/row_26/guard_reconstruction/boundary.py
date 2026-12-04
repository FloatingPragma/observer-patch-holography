"""Which fixed-volume area responses fit the archived two-birth survey?

Take ds² = Ω(r)²(-dt² + dr² + r² dω²) in the stationary comparison chart,
centred at the first birth owner. The native instruments retain their own
source, schedules and readouts. Positive Ω preserves every marked causal
relation and null ray. All named stations have Ω=1, so their local clock
intervals and light bearings agree across the comparisons.

The five-clock Collider acquisition measures a returned field marker after
changing a remote shutter. Its exact first-front matrix excludes shortest
geodesic ranges in these charts and admits a branched arrival tree. Each
completion carries this same local material and field protocol as supplied;
its measured hand records are separate from the ideal optical intervals.

For centre-to-station curves on a static spatial slice, the length is at least
the integral of Ω dr along the monotone radial segment, which attains equality.
Thus each constant-r surface bounds a proper geodesic ball. Within the first
shell take Ω³=1+a F'/r². F vanishes both at the centre and at the boundary B.
The ball volume, 4π times the integral of r² Ω³ dr up to B, is exactly fixed
for every source setting. The reflected exterior perturbation cancels the
entire change of radial length before the first exterior station. The cutoff
has a zero of order six at each support edge, making Ω at least C⁴ there.

At B the area is 4πB²(1+a)^(2/3). A stationary comparison beacon can be
placed by central radar range B. Two signals sent T centre ticks apart then
arrive T Ω(B) tick periods apart on the calibrated beacon. The reciprocal
reading is T/Ω(B). These are calculated clock intervals in the comparison
metrics. The archive supplies neither this boundary clock nor its calibration.
"""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import ceil, comb, expm1, floor, log, log1p, pi
from pathlib import Path

from ...receipts import matches
from . import arrival_tree


HERE = Path(__file__).resolve().parent
RIM = HERE.parent / "rim_capacity"
CENTER = 1597173349
RADIUS = 118
WIDTH = 1 / 8
ORDINARY = Fraction(6, 11)
HELD = Fraction(25, 44)
TICKS = 2**30
AREA = 4 * pi * RADIUS**2


def require(condition, message):
    if not condition:
        raise ValueError(message)


def squared_distance(p, q):
    return sum((a - b)**2 for a, b in zip(p, q, strict=True))


def survey(sites, owners, events):
    """Test every possible named owner as the centre on the supplied chart."""
    bounds = {}
    for home in owners:
        squared = {a: squared_distance(sites[home], p) for a, p in sites.items()}
        inside = max((squared[a], a) for a in owners)
        outside = min((value, a) for a, value in squared.items() if a not in owners)
        bounds[str(home)] = dict(last_member=list(inside), first_exterior=list(outside))
    admissible = [int(a) for a, v in bounds.items() if v["last_member"][0] < v["first_exterior"][0]]
    require(admissible == [CENTER], "The named centres selecting this six-owner region changed")
    selected = bounds[str(CENTER)]
    require(
        selected["last_member"][0] < (RADIUS - WIDTH)**2
        and (RADIUS + 3 * WIDTH)**2 < selected["first_exterior"][0],
        "A named clock lies within the chart deformation",
    )
    relations = [
        (100 * (t - s))**2 - squared_distance(sites[a], sites[b])
        for (a, t), (b, s) in combinations(events, 2)
    ]
    require(0 not in relations, "A marked pair lies on a light cone")
    return bounds, {"ordered": sum(q > 0 for q in relations), "unordered": sum(q < 0 for q in relations)}


def profile(r):
    """F'(r)/r², for F=(r-B) B² (1-y²)^6 and y=(r-B)/w inside the shell."""
    y = (r - RADIUS) / WIDTH
    if abs(y) >= 1:
        return 0.0
    return (RADIUS / r)**2 * (1 - y*y)**5 * (1 - 13*y*y)


def lapse(r, amplitude):
    """Positive conformal factor, with a reflected exterior shell for radial lengths."""
    edge = RADIUS + WIDTH
    reflected = r > edge
    sample = 2 * edge - r if reflected else r
    delta = expm1(log1p(amplitude * profile(sample)) / 3)
    return 1 - delta if reflected else 1 + delta


def clock_interval(ratio):
    """Count ticks between two arrivals with an arbitrary receiver phase."""
    return [floor(TICKS * ratio) - TICKS, ceil(TICKS * ratio) - TICKS]


def readout(sign):
    # One squared comparison length is assigned to the ordinary area unit ℓ★².
    # The forecast fixes the example amplitude; it is not fitted to a tick count.
    gain = sign * log(5) / AREA
    change = gain * float(HELD - ORDINARY)
    clock = lapse(RADIUS, change)
    return {
        "ordinary_area_slope_square_units_per_agreement": round(2 * AREA * gain / 3, 10),
        "held_area_change_square_units": round(AREA * expm1((2/3) * log1p(change)), 10),
        "boundary_ticks_minus_central_emission_count": clock_interval(clock),
        "centre_ticks_minus_boundary_emission_count": clock_interval(1 / clock),
    }


def source_count_forecast(ordinary, held, sign):
    """Two separate N-tick emissions. Each arrival count has its own phase."""
    # Loose rational enclosures for ln(5) and pi suffice for rounding each
    # receiver's integer count. The central detector has exactly TICKS ticks.
    gains = [sign * Fraction("1.60943") / (4*RADIUS**2*Fraction("3.14160")),
             sign * Fraction("1.60944") / (4*RADIUS**2*Fraction("3.14159"))]

    def floor_ticks(cube):
        lo, hi = 0, 2*TICKS
        while hi-lo > 1:
            mid = (hi+lo)//2
            if mid**3*cube.denominator <= TICKS**3*cube.numerator:
                lo = mid
            else:
                hi = mid
        return lo

    def counts(interval):
        require(len(interval) == 2 and 0 <= interval[0] <= interval[1] <= 1, "Invalid source interval")
        cubes = [1+g*(Fraction(str(x))-ORDINARY) for x in interval for g in gains]
        low, high = min(cubes), max(cubes)
        upper = floor_ticks(high)
        return floor_ticks(low)-TICKS, upper+int(upper**3 < TICKS**3*high)-TICKS

    base_lo, base_hi = counts(ordinary)
    held_lo, held_hi = counts(held)
    return [held_lo-base_hi, held_hi-base_lo]


def measure():
    inputs = {name: (RIM / name).read_bytes() for name in ("receipt.json", "crossings.json", "marked-material.json")}
    source, exits, colours = (json.loads(raw) for raw in inputs.values())
    require(source["manifests"] == exits["manifest_sha256"] == colours["manifest_sha256"],
            "The chart, port and material instruments use different cuts")
    owners = source["owners"]
    require(owners == exits["observed"]["owners"] and all(path[-1] in owners for path in colours["paths"]),
            "The records refer to different preparations")
    chart = source["causal_survey"]
    sites = {int(a): p for a, p in chart["positions"].items()}
    bounds, relations = survey(sites, owners, chart["named_events"])
    require(relations == chart["pair_counts"], "Stationary chart does not reproduce the archived order")

    # Integrate the interior volume change independently as a polynomial in y.
    # The radial volume integrand is proportional to (1-y²)^5 (1-13 y²).
    integral = sum((-1)**j * comb(5, j) * (Fraction(1, 2*j+1) - Fraction(13, 2*j+3))
                   for j in range(6))
    require(integral == 0, "The volume of the surveyed ball changes")
    # |profile| <= 13(B/(B-w))². This ensures positivity in both shells for
    # any agreement in [0,1] and any of the three source dependences.
    require(13 * (RADIUS/(RADIUS-WIDTH))**2 * log(5)/AREA < 0.5,
            "Conformal metric loses its positivity bound")
    result = {name: readout(sign) for name, sign in (("contracting", -1), ("flat", 0), ("expanding", 1))}
    material_path = HERE / "material.json"
    material_bytes = material_path.read_bytes()
    material = json.loads(material_bytes)
    require(material["manifest_sha256"] == source["manifests"], "Different source in the material panels")
    intervals = {p["name"]: p["source_interval"] for p in material["panels"]}
    measured = {name: source_count_forecast(intervals["ordinary"], intervals["held"], sign)
                for name, sign in (("contracting", -1), ("flat", 0), ("expanding", 1))}
    return {
        "release": source["release"],
        "run_manifest_sha256": source["manifests"],
        "rim_receipt_sha256": {name: sha256(raw).hexdigest() for name, raw in inputs.items()},
        "region_owners": owners,
        "surveyed_site_count": len(sites),
        "named_event_relations": relations,
        "squared_chart_radii_and_station_addresses_by_centre": bounds,
        "centre": CENTER,
        "boundary_radar_range_in_comparison_units": RADIUS,
        "shell_half_width_in_comparison_units": str(Fraction(WIDTH)),
        "fixed_proper_volume_in_cubic_comparison_units": f"{4*RADIUS**3} pi / 3",
        "ordinary_and_held_sign_agreement": [str(ORDINARY), str(HELD)],
        "central_or_boundary_emission_interval_in_its_own_ticks": TICKS,
        "comparison_clock_readings": result,
        "held_minus_ordinary_boundary_counts_from_material_intervals": {
            "material_receipt_sha256": sha256(material_bytes).hexdigest(),
            "simultaneous_source_interval_coverage": material["confidence_family"],
            "clock_tick_bands": measured,
        },
        "five_clock_shutter_control": arrival_tree.report(
            HERE.parent / "instrumented_survey" / "wide-readings.json", owners, source["manifests"]
        ),
        "scope": "The six-owner membership applies among the fifteen charted sites. Each comparison retains the same native port, colour and five-clock shutter protocol. The conformal metrics describe the fifteen-site causal order and the granted ideal stationary optical readings. The additional calibrated boundary beacon tests these metrics on identified signals. The five material first-front readings have a separate timing law.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = measure()
    if args.verify:
        require(matches(HERE / "boundary.json", result), "Different area comparison receipt")
        print("Verified the charted membership, fixed-volume controls and reciprocal clock predictions.")
    else:
        print(json.dumps(result, indent=2))
