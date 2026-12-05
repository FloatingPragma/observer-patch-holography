"""Recover a spherical exterior from radial radar and matched proper clocks."""

import argparse
from fractions import Fraction as Q
import json
from math import floor, ceil, nextafter, inf
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext

from model.candidate_laws.interval_echo_published_records.spherical_dust.exterior_reader import (
    light,
    stationary,
    source_counts,
)
from ...receipts import matches
from ..signed_loop import require

HERE = Path(__file__).resolve().parent
JOINT = HERE.parent / "guard_reconstruction/joint-exterior.json"
TICK = Q(1, 10**8)
iv = MPIntervalContext()
iv.dps = 55


def value(q):
    q = Q(q)
    return iv.mpf(q.numerator) / q.denominator


def measured(ticks, error=2):
    return iv.mpf([value(TICK * (ticks - error)).a, value(TICK * (ticks + error)).b])


def display(interval):
    scale = 10**10
    return [
        floor(nextafter(float(interval.a) * scale, -inf)) / scale,
        ceil(nextafter(float(interval.b) * scale, inf)) / scale,
    ]


def kernel_integral(k, w):
    near, far = 1 - k, 1 - k * w
    require(far.a > 0, "Clock ratio outside the static chart")
    return iv.ln(w) - iv.ln(far / near) + 1 / far - 1 / near


def interval_inputs(records):
    ws = [
        (measured(r["received"][1] - r["received"][0]) / measured(r["emitted"])) ** 2
        for r in records
    ]
    xs = [measured(r["round_trip"]) / 2 for r in records]
    return ws, xs


def ranged_reduction(records):
    ws, xs = interval_inputs(records)
    if not (1 < ws[0].a and ws[0].b < ws[1].a and 0 < xs[0].a < xs[1].a):
        return None
    w1, w2 = ws
    x1, x2 = xs

    def residual(k):
        return x2 * kernel_integral(value(k), w1) - x1 * kernel_integral(value(k), w2)

    hi = Q(floor(10**8 / float(w2.b)) - 1, 10**8)
    zero = Q(0)
    if not (residual(zero).a > 0 and residual(hi).b < 0):
        return None

    def boundary(definite, left):
        a, b = zero, hi
        for _ in range(70):
            m = (a + b) / 2
            if definite(residual(m)) == left:
                a = m
            else:
                b = m
        return a if left else b

    lo = boundary(lambda y: y.a > 0, True)
    hi_bound = boundary(lambda y: y.b < 0, False)
    k = iv.mpf([value(lo).a, value(hi_bound).b])
    mu = x1 / (2 * iv.sqrt(k) * kernel_integral(k, w1))
    a = 2 * mu / (1 - k)
    radii = [a, *[2 * mu / (1 - k * w) for w in ws]]
    return k, mu, radii


def radial_integral(mu, a, b):
    return b - a + 2 * mu * iv.ln((b - 2 * mu) / (a - 2 * mu))


def acquire(mu, near, far):
    # Same reference emits two marks one proper unit apart. Reflected flight
    # time comes from the independently integrated ingoing/outgoing PG speeds.
    _, a = stationary(near, float(mu))
    _, b = stationary(far, float(mu))
    out, _ = light(float(mu), near, far, 1, 512)
    back, _ = light(float(mu), far, near, -1, 512)
    first = round(b * out / float(TICK))
    second = round(b * (out + 1 / a) / float(TICK))
    two_way = round(a * (out + back) / float(TICK))
    m = value(mu)
    k = 1 - 2 * m / near
    expected = iv.sqrt(k) * radial_integral(m, near, far) * 2
    q = iv.sqrt((1 - 2 * m / far) / k)
    require(
        expected in measured(two_way) and q in measured(second - first),
        "Measured control falls outside its clock tick envelope",
    )
    return dict(emitted=round(1 / TICK), received=[first, second], round_trip=two_way)


def calibrated(arm, expected_mass):
    reference, near, far, held = (2, 4, 7, 12)
    first = acquire(expected_mass, reference, near)
    second = acquire(expected_mass, reference, far)
    answer = ranged_reduction([first, second])
    require(answer is not None, "Positive control does not identify a mass")
    k, mu, rs = answer
    require(value(expected_mass) in mu, "Mass envelope misses deposited source")
    require(
        all(v in r for v, r in zip((reference, near, far), rs, strict=True)),
        "Inferred radii miss fixture values",
    )
    # Held station's placement is in the fixture, but its readings and labels
    # at the three calibration stations were not given to the decoder.
    expected = {
        "received_elapsed": iv.sqrt((1 - 2 * mu / held) / k),
        "round_trip": iv.sqrt(k) * radial_integral(mu, rs[0], held) * 2,
    }
    record = acquire(expected_mass, reference, held)
    observed_gap = measured(record["received"][1] - record["received"][0])
    observed_return = measured(record["round_trip"])
    for observed, prediction in zip(
        (observed_gap, observed_return), expected.values(), strict=True
    ):
        require(
            prediction.a <= observed.b and observed.a <= prediction.b,
            "Held record falls outside the prediction",
        )
    return dict(
        arm=arm,
        reduced_mass=display(mu),
        radii=list(map(display, rs)),
        inferred_reference_lapse_squared=display(k),
        calibration=[first, second],
        held_expected={name: display(result) for name, result in expected.items()},
        held_radar_and_clock=record,
    )


def native_audit():
    study = json.loads(JOINT.read_text())
    out = {}
    for name in ("level2", "level202"):
        p = study[name]["optics"]
        receivers = []
        for r in p["receivers"]:
            gap = r["second_mark"] - r["first_mark"]
            require(
                gap == 4 and r["deliberate_wait"] == r["first_mark"] + 1,
                "Missing sensitive clock control",
            )
            receivers.append(
                dict(
                    head=r["exterior_head"],
                    two_mark_gap=gap,
                    native_rate_per_emitted_update=str(Q(gap, 4)),
                    first_response=r["first_mark"],
                    first_shutter_sensitive_sender_read=r[
                        "first_return_sensitive_to_side_booking"
                    ],
                )
            )
        out[name] = dict(
            reference=p["sender"],
            receivers=receivers,
            native_custody=p["archived_station_custody"],
            matched_source_pairs=p["matched_branch_pairs"],
            new_optical_contacts=p["newly_booked_optical_seams"],
            qualified_prompt_radial_roundtrips=0,
            proper_clock_transfer_established=False,
        )
    return dict(release=study["release"], manifests=study["manifests"], sites=out)


def experiment():
    counts = source_counts()
    ordinary = Q(counts["ordinary"][0])
    overlap = Q(counts["held"][1])
    arms = [
        calibrated(label, mass / 4)
        for label, mass in (("ordinary", ordinary), ("held", ordinary + overlap))
    ]
    require(
        arms[0]["reduced_mass"][1] < arms[1]["reduced_mass"][0],
        "Clock ruler failed to distinguish two source masses",
    )
    blank = [acquire(Q(0), 2, r) for r in (4, 7)]
    require(
        ranged_reduction(blank) is None, "Flat clocks cannot identify absolute radii"
    )
    altered = [dict(r) for r in arms[1]["calibration"]]
    altered[1]["round_trip"] = altered[0]["round_trip"]
    ws, xs = interval_inputs(altered)
    require(
        (xs[1] / xs[0]).b < (iv.ln(ws[1]) / iv.ln(ws[0])).a
        and ranged_reduction(altered) is None,
        "Echo mutation no longer excludes the positive Schwarzschild branch",
    )
    return dict(
        positive_controls=arms,
        flat_control=blank,
        mismatched_echo_rejected=True,
        same_ordinary_count=str(ordinary),
        extra_count=str(overlap),
        native_audit=native_audit(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = experiment()
    if args.write:
        (HERE / "receipt.json").write_text(json.dumps(data, indent=2) + "\n")
    else:
        require(
            matches(HERE / "receipt.json", data), "Stored radial-clock receipt differs"
        )
    for arm in data["positive_controls"]:
        print(arm["arm"], arm["reduced_mass"], arm["radii"])
