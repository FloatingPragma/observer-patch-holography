"""Recover null multipliers, speeds and rod lengths from independent material radar records."""

from itertools import combinations

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import overlap_records
from ...clock_readout import run_cli
from .clocks import (
    COMPARISONS,
    SHOTS,
    read_event,
    divide,
    intersects,
    minus,
    radar_position,
    radar_time,
    clock_span,
    stamps,
    times,
)
from .rail import BANK, SPEEDS, STARTS, carry_token, echoes, geodesic, meetings

SEEDS = (621211, 621212)
CAL = (8, 0)
MAIN = ((0, 0), (4, 4), (4, -4), (8, 0), (12, 4), (12, -4), (16, 0))
FAST = ("home", "east", "west")
SLOW = ("slow_east", "slow_west")
# Deliberately prescribe marker movement and use identical end tokens at both read times.
# On the slow_east trajectory with offsets -20 and +20:
# E reads the two ends at epochs -6 and 9; W reads them at 6 and -6.
MOVING_ROD = {"slow_east": ((-6, -22), (9, 23)), "slow_west": ((6, -18), (-6, 18))}
PAIRS = [*combinations(FAST, 2), ("home", "slow_east"), ("home", "slow_west"), SLOW]


def events():
    schedule = {ev: set(SPEEDS) for ev in MAIN}

    def include(ev, frames):
        schedule.setdefault(ev, set()).update(frames)

    for name, direction in (("east", 1), ("west", -1)):
        include((10, 6 * direction), ("home", name))
        include((8, 5 * direction), ("home",))
        include((11, 5 * direction), (name,))
        include((19, 5 * direction), (name,))
    for reader, ends in MOVING_ROD.items():
        for event in ends:
            include(event, (reader,))
    include((12, 4), SLOW)
    return {ev: tuple(f for f in SPEEDS if f in frames) for ev, frames in sorted(schedule.items())}


def bounds(uv_a, uv_b):
    return [divide(b, a) for a, b in zip(uv_a, uv_b, strict=True)]


def forecast(scale, uv):
    return [times(factor, component) for factor, component in zip(scale, uv, strict=True)]


def summaries(traces, training, clock_mode, common):
    dec = {f: stamps(bank) for f, bank in traces.items()}
    receipts = {tuple(item["event_time_position"]): item["panels"] for item in common}

    def read(f, ev):
        return read_event(dec[f], receipts[ev][f])

    pairs = {}
    for a, b in PAIRS:
        key = f"{a}_to_{b}"
        train = training[key]["clocks"]
        calibration = training[key]["common_event"]["panels"]
        refs = [read_event(stamps(train[f]), calibration[f]) for f in (a, b)]
        scale = bounds(*refs)
        hold = [(ev, read(a, ev), read(b, ev)) for ev in MAIN if ev not in (CAL, (0, 0))]
        passed = sum(
            all(intersects(x, y) for x, y in zip(forecast(scale, src), dest, strict=True))
            for _, src, dest in hold
        )
        # The timelike held event has two positive null components.
        qa = times(*read(a, (12, 4)))
        qb = times(*read(b, (12, 4)))
        mult = times(*scale)
        pairs[key] = {
            "null_factors_99": scale,
            "interval_multiplier_99": mult,
            "held_interval_ratio_99": divide(qb, qa),
            "held_coordinate_pairs": len(hold),
            "held_agree": passed,
        }
        if passed != len(hold):
            raise ArithmeticError("independent held radar timestamps miss the fitted null factors")
    abc = [
        pairs[f"{a}_to_{b}"]["null_factors_99"]
        for a, b in (("home", "east"), ("east", "west"), ("home", "west"))
    ]
    composed = [times(x, y) for x, y in zip(*abc[:2], strict=True)]
    if not all(intersects(x, y) for x, y in zip(composed, abc[2], strict=True)):
        raise ArithmeticError("independently acquired triple overlap misses composition")

    fast_rod = {}
    for f, direction in (("east", 1), ("west", -1)):
        origin = (8, 0)
        far = (11, 5 * direction)
        length = minus(radar_position(read(f, far)), radar_position(read(f, origin)))
        base = minus(radar_position(read("home", (8, 5 * direction))), radar_position(read("home", origin)))
        if direction == -1:
            length, base = [times((-1.0, -1.0), v) for v in (length, base)]
        speed_ev = read("home", (10, 6 * direction))
        traveller_hand = radar_time(read(f, (10, 6 * direction)))
        simultaneous = minus(radar_time(read(f, far)), radar_time(read(f, origin)))
        shifted = minus(radar_time(read(f, (19, 5 * direction))), radar_time(read(f, origin)))
        if not intersects(simultaneous, (0.0, 0.0)) or intersects(shifted, (0.0, 0.0)):
            raise ArithmeticError("near and independently late far-end tags failed simultaneity check")
        fast_rod[f] = {
            "rest_rod_radians_99": base,
            "moving_rod_radians_99": length,
            "moving_divided_by_rest_99": divide(length, base),
            "velocity_in_home_front_units_99": divide(radar_position(speed_ev), radar_time(speed_ev)),
            "traveller_hand_over_home_radar_duration_99": divide(traveller_hand, radar_time(speed_ev)),
            "rod_radar_time_difference_99": simultaneous,
            "changed_far_time_difference_99": shifted,
        }
    lengths, time_checks = {}, {}
    for f, (left, right) in MOVING_ROD.items():
        ends = [read(f, ev) for ev in (left, right)]
        lengths[f] = minus(radar_position(ends[1]), radar_position(ends[0]))
        time_checks[f] = minus(radar_time(ends[1]), radar_time(ends[0]))
        if not intersects(time_checks[f], (0.0, 0.0)):
            raise ArithmeticError("driven rod ends miss the named observer's simultaneity")
    relative = read("slow_west", (12, 4))
    slow_rod = {
        "radians_99": lengths,
        "far_minus_near_time_99": time_checks,
        "opposite_divided_by_comoving_99": divide(lengths["slow_west"], lengths["slow_east"]),
        "relative_speed_in_front_units_99": divide(radar_position(relative), radar_time(relative)),
        "comoving_hand_over_opposite_radar_duration_99": divide(
            radar_time(read("slow_east", (12, 4))), radar_time(relative)
        ),
    }
    expected = 1 if clock_mode == "four_in_five" else 25 / 16
    if any(
        not intersects(pairs["home_to_" + f]["held_interval_ratio_99"], (expected, expected))
        for f in ("east", "west")
    ):
        raise ArithmeticError("held home/traveller interval outside simultaneous bounds")
    if clock_mode == "ordinary" and any(
        intersects(pairs["home_to_" + f]["held_interval_ratio_99"], (1.0, 1.0)) for f in ("east", "west")
    ):
        raise ArithmeticError("clock precision insufficient to resolve the rest-chart discrepancy")
    return {
        "pairs": pairs,
        "triple_home_to_west_composed_99": composed,
        "stationary_rod": fast_rod,
        "moving_rod": slow_rod,
    }


def run():
    """Execute simultaneous tagged events on five native relay itineraries in two simulated labs."""
    path = geodesic()
    schedule = events()
    labs, summary = [], []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        stock = overlap_records(law.SECTORS[0] / 3, law.SECTORS[1] / 3, rng, 2**22)
        s = np.sqrt(stock["phi_estimate"])
        travellers = {f: carry_token(f, -48, 48, rng) for f in SPEEDS}
        masks = {f: v[2] for f, v in travellers.items()}
        rods = {offset: carry_token("slow_east", -9, 12, rng, offset=offset) for offset in (-20, 20)}
        anchors = {x: rng.integers(0, 2, STARTS) for x in (-5, 0, 5)}
        sources = {ev: (anchors[ev[1]], np.ones(STARTS, bool)) for ev in schedule if ev[1] in anchors}
        for ends in MOVING_ROD.values():
            for offset, ev in zip((-20, 20), ends, strict=True):
                sources[ev] = rods[offset][1], rods[offset][2][ev[0]]
        for frame, ev in (("east", (10, 6)), ("west", (10, -6)), ("slow_east", (12, 4))):
            sources[ev] = travellers[frame][1], masks[frame][ev[0]]
        common = [
            echoes(ev, frames, rng, source=sources.get(ev), observers=masks, raw=ev == (4, 4))
            for ev, frames in schedule.items()
        ]
        cut = echoes((12, 4), ("home",), rng, cut=True)
        if cut["all_chart_keys"] or any(r["all_chart_keys"] < 0.90 * STARTS for r in common):
            raise ArithmeticError("held encounters or blocked-link control failed")
        tokens = {f: v[0] for f, v in travellers.items()}
        rod = {str(offset): v[0] for offset, v in rods.items()}
        snapshots = {}
        modes = {}
        for mode in ("ordinary", "four_in_five"):
            traces = {}
            for frame in SPEEDS:
                bounds_seen = [n for ev, fs in schedule.items() if frame in fs for n in meetings(frame, ev)]
                traces[frame] = clock_span(path, s, frame, mode, bounds_seen, rng)
            training = {}
            for a, b in PAIRS:
                clocks = {f: clock_span(path, s, f, mode, meetings(f, CAL), rng) for f in (a, b)}
                training[f"{a}_to_{b}"] = {
                    "clocks": clocks,
                    "common_event": echoes(CAL, (a, b), rng, source=sources[CAL], observers=masks),
                }
            readings = summaries(traces, training, mode, common)
            snapshots[mode] = {"clocks": traces, "calibration_pairs": training}
            modes[mode] = readings
        labs.append(
            {
                "seed": seed,
                "contrast_stocks": stock,
                "held_coincidences": common,
                "cut_link": cut,
                "traveller_tokens": tokens,
                "rod_end_tokens": rod,
                "stationary_marker_bits": {
                    str(x): np.bincount(v, minlength=2).tolist() for x, v in anchors.items()
                },
                "modes": snapshots,
            }
        )
        summary.append(
            {
                "seed": seed,
                "min_all_chart_key_fraction": min(r["all_chart_keys"] / STARTS for r in common),
                "clock_comparisons": modes,
            }
        )
    return {
        "schema": "mv.openwave.21.radar_frames.v1",
        "law": law.NAME,
        "port_geodesic": path,
        "origin_index": len(path) // 2,
        "private_events_per_panel": STARTS,
        "cross_swaps_per_rail": BANK,
        "clock_shots": SHOTS,
        "simultaneous_signed_means_budget": COMPARISONS,
        "labs": labs,
        "summary": summary,
    }


if __name__ == "__main__":
    run_cli(__file__, run)
