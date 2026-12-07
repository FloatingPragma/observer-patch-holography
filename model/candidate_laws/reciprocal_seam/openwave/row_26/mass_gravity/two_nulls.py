"""Weigh each tagged arm before forming the two zero-work means."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from model.candidate_laws.interval_echo.openwave.row_27_metric.dust_exterior import (
    dust_clocks,
)
from ..radial_clock_ruler import replay as clock
from ...receipts import matches

HERE = Path(__file__).resolve().parent
RATIOS = tuple(map(Q, ("11/10", "47/46", "125/118", "161/146")))
iv = clock.iv


def compactness(x, q):
    return (x - 1) / (2 * (x - q))


def nulls(differences):
    one, two, three = differences
    return (two + 16 * three) / 17, (one + 33 * three) / 34


def cross(values):
    f, a, b, c = values
    return (f - b) * (a - c) / ((f - c) * (a - b))


def squared_period(record):
    first, last = record["received"]
    return (clock.measured(last - first) / clock.measured(record["emitted"])) ** 2


def trial(radius_ratio, reference_boxes, mixtures):
    # Same inner radius throughout each family, in the fixture's length unit.
    # Changing the ratio between families leaves all four clock ratios possible.
    u = [compactness(x, radius_ratio) for x in RATIOS]
    exact = [u[0] - ui for ui in u[1:]]
    assert all(0 < v < Q(1, 2) for v in u)
    assert all((1 - 2 * radius_ratio * v) / (1 - 2 * v) == x for v, x in zip(u, RATIOS))
    expected = nulls(exact)
    inner = 6
    outer, mu = float(inner / radius_ratio), float(inner * u[0])
    periods = [clock.acquire(inner * v, inner, outer) for v in u]
    period_boxes = [squared_period(r) for r in periods]
    for x, box, reference in zip(RATIOS, period_boxes, reference_boxes, strict=True):
        assert clock.value(x) in box and clock.value(x) in reference
    outgoing = dust_clocks.two_marks(mu, inner, outer)
    returning = dust_clocks.two_marks(mu, outer, inner, reverse=True)
    # Compare reciprocal bearings on the common F preparation. The inverse
    # receives only local bearings and the radial squared-period interval.
    angle_tolerance = iv.mpf(["-0.00000001", "0.00000001"])
    a = iv.mpf(str(returning["receiver_bearing_radians"])) + angle_tolerance
    b = iv.mpf(str(outgoing["receiver_bearing_radians"])) + angle_tolerance
    q = iv.sin(b) / (iv.sqrt(period_boxes[0]) * iv.sin(a))
    assert clock.value(radius_ratio) in q
    masses = [compactness(x, q) for x in period_boxes]
    diffs = [masses[0] - v for v in masses[1:]]
    means = [
        sum(clock.value(p) * d for p, d in zip(row, diffs, strict=True))
        for row in mixtures
    ]
    for e, bound in zip(expected, means, strict=True):
        assert clock.value(e) in bound
    if radius_ratio == Q(1, 2):
        assert expected == (0, 0)
    else:
        assert all(bound.a > 0 for bound in means)
    return dict(
        inner_radius=inner,
        outer_radius=str(inner / radius_ratio),
        final_and_starting_mass_lengths=[str(inner * v) for v in u],
        radial_clock_records=periods,
        forward=outgoing,
        reverse=returning,
        recovered_radius_ratio=clock.display(q),
        mass_differences_over_inner_radius=[str(v) for v in exact],
        balanced_means_exact=[str(v) for v in expected],
        balanced_mean_intervals=[clock.display(v) for v in means],
    )


def run():
    source = HERE / "clock/result.json"
    stress = HERE / "stress/result.json"
    records = json.loads(source.read_bytes())
    # Source energy differences and tagged mixtures are inputs from the native run.
    controls = json.loads(stress.read_bytes())
    assert controls["manifests"] == records["run_manifest_sha256"]
    work = list(map(Q, records["native"]["level2"]["closed_material_differences"]))
    probabilities = [
        tuple(map(Q, mix["weights"])) for mix in controls["balanced_mixtures"]
    ]
    assert probabilities == [(Q(0), Q(1, 17), Q(16, 17)), (Q(1, 34), Q(0), Q(33, 34))]
    for key, panel in controls["panels"].items():
        assert [
            sum(Q(arm[k]) for k in ("load", "exchange", "electric"))
            for arm in panel["arms"]
        ] == work
        assert records["native"][key.removeprefix("level202-r")][
            "three_arm_electric_marks_identical_before_after"
        ]
    assert work == [Q(33, 2), 8, Q(-1, 2)]
    assert all(
        sum(p * w for p, w in zip(row, work, strict=True)) == 0 for row in probabilities
    )
    assert cross([0, *work]) == cross(RATIOS) == -32
    bins = records["synthetic_static_clock_control"]["clock_bins"]
    boxes = [squared_period(r) for r in bins]
    assert all(clock.value(x) in b for x, b in zip(RATIOS, boxes, strict=True))
    assert (
        boxes[1].b < boxes[2].a and boxes[2].b < boxes[0].a and boxes[0].b < boxes[3].a
    )
    return dict(
        release=records["release"],
        run_manifest_sha256=records["run_manifest_sha256"],
        input_sha256={
            str(p.relative_to(HERE)): sha256(p.read_bytes()).hexdigest()
            for p in (source, stress)
        },
        work=list(map(str, work)),
        mixtures=[list(map(str, row)) for row in probabilities],
        squared_period_ratios=list(map(str, RATIOS)),
        cross_ratio="-32",
        same_drop_speed_squared=[str(1 - 1 / x) for x in RATIOS],
        positive=trial(Q(1, 2), boxes, probabilities),
        alternative=trial(Q(3, 4), boxes, probabilities),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = HERE / "two-nulls.json"
    result = run()
    if args.write:
        receipt.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif not matches(receipt, result):
        raise SystemExit("Two-mixture and bearing comparison differs")
    print("Verified both balanced source comparisons and the angular control.")
