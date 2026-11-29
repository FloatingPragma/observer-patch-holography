"""Reconstruct calibrated two-quadrature receiver clocks from counted projections."""

import cmath
import hashlib
import json
import math


LOG_BUDGET = math.log(2 * 10000 / 0.005)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def width(n):
    return math.sqrt(LOG_BUDGET / (2 * n))


def dark_upper(k, n):
    """Upper-tail inversion of the Bernoulli Chernoff bound."""
    if k == n:
        return 1.0
    if not k:
        return -math.expm1(-LOG_BUDGET / n)
    phat = k / n
    lo, hi = phat, 1.0
    for _ in range(60):
        candidate = (lo + hi) / 2
        if candidate >= 1.0:
            break
        kl = phat * math.log(phat / candidate) + (1 - phat) * (
            math.log1p(-phat) - math.log1p(-candidate)
        )
        if kl * n <= LOG_BUDGET:
            lo = candidate
        else:
            hi = candidate
    return hi


def reduce_fringe(directory, reference_sha, spin):
    raw = json.loads((directory / "fringe-counts.json").read_bytes())
    require(
        raw["design_sha256"]
        == hashlib.sha256((directory / "FRINGE.md").read_bytes()).hexdigest()
        and raw["reference_data_uncompressed_sha"] == reference_sha,
        "held Ramsey protocol or prior calibration differs",
    )
    sources = ("high", "low", "p1")
    expected = {
        f"{route}-{s}-{source}-{launch}-{law}"
        for route in ("AB", "BA")
        for s in (0, 1)
        for source in sources
        for launch in (0, 1)
        for law in ("native", "slow")
    }
    require(
        set(raw["banks"]) == expected
        and set(raw["literal"]) == {key for key in expected if "-p1-1-" in key},
        "missing held Ramsey cohort",
    )
    for name, n in (("banks", 2**38), ("literal", 2**16)):
        for bank in raw[name].values():
            require(len(bank) == 3, "missing Ramsey analyzer")
            for analyzer in bank:
                require(
                    len(analyzer) == 4
                    and all(
                        len(pair) == 2 and all(type(c) is int and c >= 0 for c in pair)
                        for pair in analyzer
                    )
                    and sum(map(sum, analyzer)) == n,
                    "Ramsey enrollment or absent timeout",
                )
    literal_max = 0.0
    for key, bank in raw["literal"].items():
        for direct, grouped in zip(bank, raw["banks"][key]):
            for db, gb in zip(direct, grouped):
                for dc, gc in zip(db, gb):
                    diff = abs(dc / 2**16 - gc / 2**38)
                    literal_max = max(diff, literal_max)
                    require(
                        diff <= width(2**16) + width(2**38),
                        "raw sequential Ramsey readout disagrees with grouped counts",
                    )
    native, slow = [], []
    per_species = {}
    missing = []
    grouped_word_mean = {}
    for key, bank in raw["banks"].items():
        route, s, source, release, law = key.split("-")
        gap_lo, gap_hi = spin[f"east-0-{s}"]["joint_99"]
        gap = raw["gaps"][s]
        require(
            gap_lo <= gap <= gap_hi, "Ramsey reference differs from spin measurement"
        )
        clock_gap_error = max(gap - gap_lo, gap_hi - gap)
        if law == "native":
            grouped_word_mean[(route, s, source, release)] = (
                sum(w.bit_count() * sum(pair) for w, pair in enumerate(bank[0])) / 2**38
            )
        for w in range(4):
            bins = [x[w] for x in bank]
            ns = list(map(sum, bins))
            if 0 in ns:
                missing.append([key, w])
                continue
            z = complex(*(2 * bins[j][1] / ns[j] - 1 for j in range(2)))
            n = w.bit_count()
            errors = 2 * math.hypot(width(ns[0]), width(ns[1]))
            departure = abs(z - cmath.exp(1j * n * gap))
            rival_distance = min(
                abs(z - cmath.exp(1j * alt * gap)) - errors - alt * clock_gap_error
                for alt in range(3)
                if alt != n
            )
            dark_probability = bins[2][0] / ns[2]
            dark_bound = dark_upper(bins[2][0], ns[2])
            tail = min(1, 2 * dark_bound / (1 - math.cos(0.1 * gap_lo)))
            item = {
                "setting": key,
                "receiver_word": w,
                "negative_visits": n,
                "x": z.real,
                "y": z.imag,
                "point_fringe_departure": departure,
                "joint_departure_upper": departure + errors + n * clock_gap_error,
                "joint_departure_lower": max(
                    0, departure - errors - n * clock_gap_error
                ),
                "rival_phase_distance_lower": rival_distance,
                "dark": dark_probability,
                "dark_upper": dark_bound,
                "conditional_tail_bound": tail,
            }
            if law == "native":
                native.append(item)
                require(
                    item["joint_departure_lower"] == 0 and rival_distance > 0,
                    "native phase misses counted visits or admits a rival appointment",
                )
                require(tail < 1, "bounded clock tail unresolved")
                per_species.setdefault(s, []).append(item)
            else:
                slow.append(item)
    require(
        not missing and len(native) == len(slow) == 96, "unenrolled held local word"
    )
    altered = max(slow, key=lambda x: x["joint_departure_lower"])
    require(
        altered["joint_departure_lower"] > 0.2 and altered["dark"] > 0.05,
        "held slower comparison did not falsify the reference",
    )
    means = {}
    for rt in ("AB", "BA"):
        for s in ("0", "1"):
            diffs = []
            for release in ("0", "1"):
                val = (
                    grouped_word_mean[(rt, s, "high", release)]
                    - grouped_word_mean[(rt, s, "low", release)]
                )
                radius = 4 * width(2**38)
                diffs.append(val)
                means[f"{rt}-s{s}-release_{release}"] = {
                    "mean_high_minus_low": val,
                    "joint_counting_interval": [val - radius, val + radius],
                }
            change = diffs[1] - diffs[0]
            means[f"{rt}-s{s}-pulse_interaction"] = {
                "mean_high_minus_low": change,
                "joint_counting_interval": [change - 2 * radius, change + 2 * radius],
            }
    return {
        "reference_gap_radians": raw["gaps"],
        "native_complete_word_readings": len(native),
        "altered_complete_word_readings": len(slow),
        "missing_word_readings": missing,
        "new_native_route_or_changed_control_histories": len(raw["literal"])
        * 3
        * 2**16,
        "grouped_terminal_settings": len(raw["banks"]) * 3,
        "literal_grouped_largest_joint_probability_difference": literal_max,
        "worst_native_point_fringe_departure": max(
            x["point_fringe_departure"] for x in native
        ),
        "worst_native_true_fringe_departure_upper": max(
            x["joint_departure_upper"] for x in native
        ),
        "nearest_other_duration_distance_lower": min(
            x["rival_phase_distance_lower"] for x in native
        ),
        "largest_slow_seam_fringe_rejection": altered,
        "per_clock": {
            s: {
                "maximum_observed_dark": max(x["dark"] for x in records),
                "maximum_dark_upper": max(x["dark_upper"] for x in records),
                "worst_tail_if_random_time_and_window": max(
                    x["conditional_tail_bound"] for x in records
                ),
            }
            for s, records in per_species.items()
        },
        "clock_distribution_on_ramsey_preparation": means,
        "coverage": "At least 99% for all fringe grouped and literal counting events together, conditional on the earlier calibrations. Including their separate 99% confidence family gives at least 98%. Tail bounds additionally assume the stated bounded scalar-time fringe model.",
    }
