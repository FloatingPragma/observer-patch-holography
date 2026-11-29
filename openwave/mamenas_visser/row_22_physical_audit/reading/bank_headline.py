"""Reduce complete published observer banks without importing the producer."""

import argparse
import copy
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
GROUPS = 4096
ALPHA = 0.01


def bound(span, n):
    return span * math.sqrt(math.log(2 * GROUPS / ALPHA) / (2 * n))


def expect(test, message):
    if not test:
        raise ValueError(message)


def nuclear(record):
    n = record["shots"]
    for lab in record["independent_sign_labs"].values():
        for name, (live, fresh) in {
            "trace": (0, 1 / 3),
            "cyclic": (0.5, 1 / 3),
            "low_high": (0, 0.25),
        }.items():
            for key, forecast in (("live_minus", live), ("fresh_minus", fresh)):
                neg, pos = lab[name][key]
                expect(
                    neg + pos == n and abs(neg / n - forecast) < bound(1, n),
                    "wrong delivered cross-sign bank",
                )
    source = record["native_four_port_stations"]
    anchor = 2.2245662
    intervals = []
    for lab in source["stations"].values():
        diff = {}
        for key, arms in lab.items():
            total = error = 0.0
            for name, rec in arms.items():
                counts = rec["complete_energy_counts_from_heralds"]
                accepted = sum(counts)
                expect(
                    accepted + sum(rec["first_refusals_then_elsewhere"])
                    == source["original_starts_per_arm"],
                    "lost nuclear launch",
                )
                mean = sum(i * c for i, c in enumerate(counts)) / accepted
                ideal = sum(
                    i * p for i, p in enumerate(rec["energy_distribution_given_herald"])
                )
                n, k = map(int, key.split(","))
                # Four measured ports span eight rungs. Spectators can add a varying upper count.
                span = 8 + min(n - 2, k) - max(0, k - 2)
                guard = bound(span, accepted)
                expect(abs(ideal - mean) < guard, "pulse energy bank")
                total += (1 if name == "split" else -1) * mean
                error += guard
            diff[key] = (total - error, total + error)
        ref = diff["2,1"]
        test = diff["3,0"]
        interval = [
            (anchor - 4e-7) * test[0] / ref[1],
            (anchor + 4e-7) * test[1] / ref[0],
        ]
        expect(
            interval[0] > 6.2572301 + 4e-7
            and 6.3336582 > interval[0]
            and 6.3336582 < interval[1],
            "calibrated held tritium bank",
        )
        intervals.append(interval)
    model = record["matched_calorimeter"]["mean"]["pulse_as_separation_MeV"]
    expect(
        abs(max(model.values()) - 6.3336581563) < 1e-9, "independent mean-pulse ceiling"
    )
    return {
        "tritium_assignment_pulse_prediction_intervals_MeV": intervals,
        "largest_ideal_MeV": max(model.values()),
    }


def colour(record):
    result = {}
    n = record["shots"]
    for study in record["studies"]:
        m = study["bank"]
        expected = study["slow_mode_amplitude"]
        for pos, neg in study["slow_mode_complete_counts"]:
            expect(
                pos + neg == n and abs((pos - neg) / n - expected) < bound(2, n),
                "renewed slow clock return",
            )
        routes = study["routes"].values()
        expect(len(study["routes"]) == 21, "missing route")
        exponents = []
        coefficients = []
        for path in routes:
            coefficients.append(path["asymptotic_coefficient"])
            exponents.append(path["asymptotic_exponent"])
            for t, obs in path["holds"].items():
                for pos, neg in obs["XY_axis_X_counts"]:
                    expect(
                        pos + neg == n
                        and abs((pos - neg) / n - obs["X"]) < bound(2, n),
                        "closed colour read",
                    )
        expect(max(exponents) - min(exponents) < 3e-12, "separation-dependent exponent")
        expect(
            min(map(abs, coefficients)) > 1.0e-6,
            "leading axis inaccessible on a reported route",
        )
        if m in (8, 64):
            expect(
                study["max_singular"] < 0.99999
                and max(exponents) > 1e-4
                and expected < 0.96,
                "single-axis clock in place of renewed calibrated banks",
            )
        else:
            expect(
                abs(expected - 1) < 1e-10 and abs(max(exponents)) < 1.0e-11,
                "tracial or one-sign limit",
            )
        result[str(m)] = {
            "common_exponent": max(exponents),
            "least_abs_coefficient": min(map(abs, coefficients)),
        }
    return result


def clock_interval(hand, n):
    wait = hand["wait"]
    xy = []
    for axis in ("X", "Y"):
        c = hand["XY_plus_minus_other_refusal"][axis]
        expect(sum(c) == n, "lost late mode comparison")
        xy.append((c[0] - c[1]) / n)
    z = complex(*xy)
    delta = math.sqrt(2) * bound(2, n)
    for actual, forecast in zip(xy, hand["signed_return"], strict=True):
        expect(abs(actual - forecast) < bound(2, n), "late Ramsey clock")
    phase = math.atan2(z.imag, z.real) / wait
    radius_error = math.asin(delta / abs(z)) / wait
    lo = max(1.0e-12, abs(z) - delta) ** (1 / wait)
    hi = min(1.0, abs(z) + delta) ** (1 / wait)
    width = lambda r: 2 * math.asin(min(1.0, (1 - r) / (2 * math.sqrt(r))))
    return (phase - radius_error, phase + radius_error), (width(hi), width(lo))


def orbital(record):
    result = {}
    pilots = record["pilots_per_bank"]
    shots = record["parked_and_mobile_shots"]
    for cells, b in record["boards"].items():
        data = {}
        for key, rec in b["runs"].items():
            obs = rec["comparison"]
            if cells in ("80", "320") or (cells == "20" and key == "mean"):
                expect(
                    len(obs["resolved_indices"]) == 1,
                    "missing or additional resolved attractive line",
                )
                expect(
                    len(obs["held_targets"]) == 2
                    and min(h["nearest_resolved_gap"] for h in obs["held_targets"])
                    > 1e-8,
                    "held hydrogenic target",
                )
            if cells == "20" and key != "mean":
                expect(
                    not obs["resolved_indices"],
                    "borderline twenty-cell acquisition changed",
                )
            if key != "mean":
                for source in ("source", "uniform"):
                    arm = rec[source]
                    for j, lab in enumerate(arm["complete_banks"]):
                        h = (
                            b["local_tag_probabilities"][j]
                            if source == "source"
                            else 1 / b["n_ports"]
                        )
                        aa, bb, ab = lab["minus_AA_BB_AB"]
                        expect(
                            abs(lab["independent_tag_count"] / pilots - h)
                            < bound(1, pilots),
                            "tag standard",
                        )
                        for count, forecast in zip(
                            (aa, bb, ab), (h * (1 - h), 0, h / 2), strict=True
                        ):
                            expect(
                                abs(count / pilots - forecast) < bound(1, pilots),
                                "pooled pilot bank",
                            )
                        s = math.sqrt(max(0, min(2, 2 * (2 * ab - aa - bb) / pilots)))
                        expect(
                            abs(s - lab["posted_s"]) < 2e-12, "wrong three-bank posting"
                        )
                        expect(
                            abs(
                                (2 * lab["parked_Y_plus"] / shots - 1)
                                - math.sin(arm["local_phase"][j])
                            )
                            < bound(2, shots),
                            "parked receiver",
                        )
                    for bank in arm["mobile"].values():
                        for i, axis in enumerate(("X", "Y")):
                            counts = bank["XY_plus_minus_other_refusal"][axis]
                            expect(
                                sum(counts) == shots
                                and abs(
                                    (counts[0] - counts[1]) / shots
                                    - bank["signed_return"][i]
                                )
                                < bound(2, shots),
                                "moving clock record",
                            )
                a, wa = clock_interval(rec["source"]["late_mode_clock"], shots)
                b0, wb = clock_interval(rec["uniform"]["late_mode_clock"], shots)
                off = [a[0] - b0[1], a[1] - b0[0]]
                if cells in ("80", "320"):
                    expect(
                        off[1] < -wa[1] - wb[1],
                        "late measured line overlaps the reference",
                    )
                data[key] = {
                    "resolved": obs["resolved_detunings"],
                    "late_shift": off,
                    "source_width": wa,
                    "uniform_width": wb,
                }
            else:
                data[key] = {"resolved": obs["resolved_detunings"]}
        result[cells] = data
    return result


CHECKS = {17: nuclear, 22: colour, 31: orbital}


def changed(n, rec):
    rec = copy.deepcopy(rec)
    if n == 17:
        for lab in rec["independent_sign_labs"].values():
            lab["trace"]["live_minus"] = lab["trace"]["fresh_minus"]
    elif n == 22:
        for s in rec["studies"]:
            if s["bank"] == 8:
                s["slow_mode_complete_counts"] = [[rec["shots"], 0]] * 2
    else:
        for b in rec["boards"].values():
            for key, r in b["runs"].items():
                if key != "mean":
                    for row in r["source"]["complete_banks"]:
                        row["posted_s"] = 0.0
    return rec


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("row", type=int, choices=CHECKS)
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    rec = json.loads((HERE / f"OW{args.row}.json").read_text())
    try:
        print(
            json.dumps(
                CHECKS[args.row](changed(args.row, rec) if args.mutate else rec),
                indent=2,
            )
        )
    except ValueError as exc:
        raise SystemExit(str(exc))
