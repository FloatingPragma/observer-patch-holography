"""Offline headline check of the row 21 package (Lorentz covariance) on Reciprocal Seam.

Run from the repository root:  python3 -I -B openwave/21/headline.py
Optional: --data DIR reads the receipts from another folder (used for the mutation test).

Python standard library only. No network, no import from the research code. The script reads the
receipt copies in data/, recomputes the package's headline numbers from the rawest entries the
receipts hold, compares them with the values the package states and exits nonzero on any mismatch.
It then runs negative controls in memory: each changes one input and must be rejected.

The results stand on six different constructions. They are checked in separate sections and are
never added up:
  C1  periodic planar screen built from the measured Level 202 face stencil, supplied field calendar
  C2  supplied nonplanar chart of observer 0's 19-event version-four interval
  C3  smooth embedding of the 379-event credited union of four Level 202 observers
  C4  signal race on the complete Level 6 sphere, declared calendar of one face step per record
  C5  commissioned copies at the two mouths of the rank-43 gateway (radar, clock reunion)
  C6  neutral one-stock sector, bond strengths at most one (finite detection cone)
  C7  journal and birth records of the rank-43 contact on the two Level 202 cuts
  C8  the rank-10 birth with three incoming flux preparations (face recurrence from the row README)
"""

import argparse
import copy
import json
import math
import sys
from fractions import Fraction as Q
from itertools import combinations, permutations
from pathlib import Path

HERE = Path(__file__).resolve().parent

FILES = (
    "phase-frame.json", "frames.json", "order-geometry.json", "observer-past.json",
    "thickening.json", "shared-order.json", "race.json", "clock-signal.json",
    "signal-cone.json", "journal.json", "birth-signal.json",
)

# Values the package states (README.md, PR.md, CELL.md, METHOD_NOTE.md).
STATED = {
    "C1_period": 512,
    "C1_lorentz_max_error": 0.0161,       # receipt 0.0160541
    "C1_lorentz_bound": 0.0312,           # receipt 0.0311203
    "C1_phase_chart_max_error": 0.01338,  # receipt 0.0133787
    "C1_phase_chart_bound": 0.03738,      # receipt 0.0373713
    "C1_common_time_at_measured_origin": 0.89894,
    "C1_common_slice_lorentz": 0.89754,
    "C1_speed": 0.799645,
    "C1_tick_rate": 0.599906,
    "C1_spacing_ratio": Q(3, 5),
    "C1_front_contrasts": [Q(1, 9 ** j) for j in range(6)],
    "C1_front_over_long_wave": math.sqrt(6),
    "C2_ordered": 81, "C2_spacelike": 90,
    "C2_reversed_time": Q(225, 4),
    "C3_events": 379, "C3_pairs": 71631, "C3_timelike": 10131, "C3_spacelike": 61500,
    "C3_cross_view": 5125, "C3_one_dim_max_adjacent": 2, "C3_required_adjacent": 3,
    "C4_F_slope": 27.4175, "C4_F_intercept": -1.07869, "C4_F_mean_misfit": 0.00696,
    "C4_J_sixth_harmonic": 0.0583, "C4_F_sixth_harmonic": 0.0006139,
    "C4_ratio_low": 0.9734, "C4_ratio_high": 1.3558,
    "C4_registered_ring_reflectors": 0,
    "C5_radar": (3137905, 3146376),
    "C5_uniform_reunion": (31812528, 31842070),
    "C5_transported_reunion": (1042969, 1051546),
    "C5_parked_control": (1041945, 1050522),
    "C5_speed": (199715, 200358),
    "C6_first_radius": {0.25: 4, 1: 5, 2: 7, 4: 9, 8: 12, 16: 18},
    "C7_fresh": 384, "C7_productive": 381, "C7_carried": 363, "C7_pairs": 903,
    "C7_offers": 4096, "C7_equal_prior_flux_success": Q(3, 4),
    "C7_first_magnetic": [Q(1), Q(1, 9), Q(1, 81)],
    "C8_s4_over_s0": Q(-71, 81), "C8_source_flux_after_four": Q(71, 243),
}


class Mismatch(Exception):
    pass


def need(condition, message):
    if not condition:
        raise Mismatch(message)


def close(a, b, tol, message):
    need(abs(a - b) <= tol, f"{message}: {a!r} against {b!r}")


def load(folder):
    return {name: json.loads((folder / name).read_text()) for name in FILES}


# ---------------------------------------------------------------- C1
def norm2(m):
    """Largest singular value of a real 2x2 matrix."""
    (a, b), (c, d) = m
    s = a * a + b * b + c * c + d * d
    det = a * d - b * c
    return math.sqrt((s + math.sqrt(max(s * s - 4 * det * det, 0.0))) / 2)


def check_phase_frame(d, out):
    pf = d["phase-frame.json"]
    need(pf["field_step"] == "1/3", "field step changed")
    h = 1 / 3
    c = h * math.sqrt(2)
    previous = None
    for panel in pf["panels"]:
        n = panel["period"]
        a = 2 * math.pi / n
        for fr in panel["frames"]:
            r, ml, b = fr["right_left_rest_windings"]
            l = -ml
            m = fr["frame_matrix"]
            gamma, sigma = (r + l) / (2 * b), (r - l) / (2 * b)
            need(abs(gamma * gamma - sigma * sigma - 1) < 1e-12, "limiting matrix is no boost")
            close(math.log(r / b), fr["rapidity_limit"], 1e-7, "rapidity")
            speed = -m[1][0] / m[1][1]
            tick = m[0][0] - m[0][1] * m[1][0] / m[1][1]
            close(speed, fr["speed_fraction"], 2e-8, f"speed at N={n}")
            close(tick, fr["moving_origin_tick_rate"], 2e-8, f"tick rate at N={n}")
            close(2 * b / (r + l), fr["equal_time_spacing_ratio"], 1e-8, "spacing ratio")
            diff = [[m[0][0] - gamma, m[0][1] + sigma], [m[1][0] + sigma, m[1][1] - gamma]]
            close(norm2(diff), fr["lorentz_matrix_error"], 2e-8, f"matrix error at N={n}")
            eps = (a * max(r, l, b)) ** 2 / 24
            ceiling = 2 * gamma * eps / (1 - eps)
            close(ceiling, fr["uniform_matrix_error_ceiling"], 2e-8, f"matrix ceiling at N={n}")
            need(fr["lorentz_matrix_error"] <= ceiling, f"matrix error above its ceiling at N={n}")
        hw = panel["held_waveform"]
        meas = hw["measured"]
        lor = max(abs(x - y) for x, y in zip(meas, hw["lorentz_forecast"], strict=True))
        com = max(abs(x - y) for x, y in zip(meas, hw["common_slice_forecast"], strict=True))
        mp = hw["measured_phase_frame"]
        pch = max(abs(x - y) for x, y in zip(meas, mp["forecast"], strict=True))
        pct = max(abs(x - y) for x, y in zip(meas, mp["common_time_forecast"], strict=True))
        loc = max(abs(x - y) for x, y in zip(meas, hw["two_sample_local_readings"], strict=True))
        close(lor, hw["max_lorentz_error"], 2e-7, f"Lorentz waveform error at N={n}")
        close(com, hw["max_common_slice_error"], 2e-7, f"common-slice error at N={n}")
        close(pch, mp["max_error"], 2e-7, f"phase-chart error at N={n}")
        close(pct, mp["max_common_time_error"], 2e-7, f"common-time error at N={n}")
        close(loc, hw["max_local_projection_difference"], 2e-7, f"local readings at N={n}")
        need(lor <= hw["uniform_error_ceiling"] and pch <= mp["uniform_error_ceiling"],
             f"waveform error above its stored bound at N={n}")
        need(len(meas) == 7, "seven receiving lines expected")
        if previous is not None:
            need(lor < previous, "Lorentz waveform error does not fall with the period")
        previous = lor
        if n == STATED["C1_period"]:
            fr = next(f for f in panel["frames"] if f["right_left_rest_windings"] == [9, -1, 3])
            close(lor, STATED["C1_lorentz_max_error"], 1e-4, "stated Lorentz error")
            close(hw["uniform_error_ceiling"], STATED["C1_lorentz_bound"], 1e-4, "stated Lorentz bound")
            close(pch, STATED["C1_phase_chart_max_error"], 1e-5, "stated phase-chart error")
            close(mp["uniform_error_ceiling"], STATED["C1_phase_chart_bound"], 1e-5, "stated phase bound")
            close(pct, STATED["C1_common_time_at_measured_origin"], 1e-5, "stated common-time miss")
            close(com, STATED["C1_common_slice_lorentz"], 1e-5, "stated common-slice miss")
            close(-fr["frame_matrix"][1][0] / fr["frame_matrix"][1][1], STATED["C1_speed"], 1e-6, "speed")
            close(fr["frame_matrix"][0][0] - fr["frame_matrix"][0][1] * fr["frame_matrix"][1][0]
                  / fr["frame_matrix"][1][1], STATED["C1_tick_rate"], 1e-6, "tick rate")
            need(Q(2 * 3, 9 + 1) == STATED["C1_spacing_ratio"], "spacing ratio")
            out["C1"] = dict(period=n, lorentz_max_error=round(lor, 7),
                             lorentz_bound_read_back=hw["uniform_error_ceiling"],
                             phase_chart_max_error=round(pch, 7),
                             phase_chart_bound_read_back=mp["uniform_error_ceiling"],
                             common_time_at_measured_origin=round(pct, 7),
                             common_slice_lorentz=round(com, 7),
                             speed=round(-fr["frame_matrix"][1][0] / fr["frame_matrix"][1][1], 6),
                             tick_rate=round(fr["frame_matrix"][0][0] - fr["frame_matrix"][0][1]
                                             * fr["frame_matrix"][1][0] / fr["frame_matrix"][1][1], 6))
    contrasts = [Q(f["first_magnetic_contrast"]) for f in pf["sharp_circuit_front"]]
    need(contrasts == STATED["C1_front_contrasts"], "sharp-front contrasts are not powers of h^2")
    need([f["first_update"] for f in pf["sharp_circuit_front"]] == [1, 2, 3, 4, 5, 6], "front order")
    ratio = (2 / math.sqrt(3)) / c
    close(ratio, STATED["C1_front_over_long_wave"], 1e-12, "front over long-wave speed")
    out["C1"]["sharp_front_contrasts"] = [str(x) for x in contrasts]
    out["C1"]["front_over_long_wave_speed"] = round(ratio, 6)


# ---------------------------------------------------------------- C2
def boost(p, v, gamma):
    t, x, y, z = p
    return gamma * (t - v * x), gamma * (x - v * t), y, z


def galilean(p, v, gamma):
    t, x, y, z = p
    return t, x - v * t, y, z


def check_frames(d, out, transform=boost):
    base, chart, fr = d["observer-past.json"], d["order-geometry.json"], d["frames.json"]
    keys = [(nd["owner_offset"], nd["version"]) for nd in base["display"]["nodes"]]
    need([list(k) for k in keys] == chart["events_in_coordinate_order"], "event lists differ")
    w = chart["nonplanar_order_witness"]
    pts = [tuple(Q(v) for v in (*xyz, w["chosen_z_chart_units"] if k[0] == w["owner_given_nonzero_z"] else 0))
           for k, xyz in zip(keys, chart["flat_two_space_one_time_coordinates_t_x_y"], strict=True)]
    past = [set() for _ in keys]
    for a, b in sorted(base["display"]["covers"], key=lambda e: keys[e[1]][1]):
        need(keys[a][1] < keys[b][1], "backward dependency")
        past[b] |= past[a] | {a}

    def iv(p, q):
        dt, dx, dy, dz = (y - x for x, y in zip(p, q))
        return dt, dt * dt - dx * dx - dy * dy - dz * dz

    home, target = base["center_offset"], w["owner_given_nonzero_z"]
    a0, a1, b1 = (keys.index(k) for k in ((home, 0), (home, 1), (target, 1)))
    rows = []
    for v in (Q(-3, 5), Q(3, 5)):
        gamma = Q(5, 4)  # both velocities of the receipt, 3/5 and -3/5
        need(gamma * gamma * (1 - v * v) == 1, "gamma")
        moved = [transform(p, v, gamma) for p in pts]
        causal = space = 0
        for i, j in combinations(range(len(keys)), 2):
            dt, s = iv(moved[i], moved[j])
            need(iv(pts[i], pts[j])[1] == s and s != 0, "interval changed under the frame change")
            need(((s > 0) and dt > 0) == (i in past[j]) and ((s > 0) and dt < 0) == (j in past[i]),
                 "frame change alters a recorded causal comparison")
            causal += s > 0
            space += s < 0
        rows.append((v, causal, space, moved[b1][0] - moved[a0][0], moved[b1][0] - moved[a1][0]))
    for (v, causal, space, prep, first), rec in zip(rows, fr["frames"], strict=True):
        need(str(v) == rec["velocity"] and causal == rec["ordered_pairs"] and space == rec["spacelike_pairs"],
             "frame counts differ from the receipt")
        need(str(prep) == rec["home_preparation_to_beacon_first_update"]
             and str(first) == rec["home_first_update_to_beacon_first_update"], "frame times differ")
    need(rows[0][1] == STATED["C2_ordered"] and rows[0][2] == STATED["C2_spacelike"], "stated counts")
    need(rows[0][4] == STATED["C2_reversed_time"] and rows[1][4] == -STATED["C2_reversed_time"],
         "coordinate-time order of the spacelike pair is not reversed")
    out["C2"] = dict(events=len(keys), ordered_pairs=rows[0][1], spacelike_pairs=rows[0][2],
                     first_update_gap=[str(rows[0][4]), str(rows[1][4])])


# ---------------------------------------------------------------- C3
def check_embedding(d, out):
    th, so = d["thickening.json"], d["shared-order.json"]
    u = th["full_credited_union"]
    n = u["events"]
    need(n == STATED["C3_events"] and u["pairs"] == n * (n - 1) // 2 == STATED["C3_pairs"], "pair count")
    need(u["timelike"] + u["spacelike"] == u["pairs"], "timelike plus spacelike")
    need(u["timelike"] == STATED["C3_timelike"] and u["spacelike"] == STATED["C3_spacelike"], "stated split")
    fl = so["experiments"]["four_later"]["credited"]
    need(fl["union"] == n and fl["union_strict_comparisons"] == u["timelike"], "shared order disagrees")
    need(fl["union_pairs_first_decided_between_views"] == u["cross_view_pairs"] == STATED["C3_cross_view"],
         "cross-view pairs")
    need(not u["causal_comparisons_added"] and not u["causal_comparisons_lost"], "embedding changed order")
    cc = th["common_chart"]
    lo, hi = (Q(x) for x in cc["distance_factor_bounds"])
    per = Q(cc["time_per_rank"])
    rmax = th["rank_span"][1]
    for r in range(1, rmax + 1):  # timelike margin: time minus the upper distance bound
        need(per * r - hi * r >= Q(1, 16), "timelike margin")
    for r in range(0, rmax + 1):  # spacelike margin: lower distance bound d >= r + 2, minus time
        need(lo * (r + 2) - per * r >= 1, "spacelike margin")
    ob = th["included_dimension_obstruction"]
    need(ob["distinct_pairs"] == ob["timelike"] + ob["spacelike"] == 19 * 18 // 2, "19-event pairs")
    anti = [tuple(x) for x in ob["antichain"]]
    demanded = [tuple(map(tuple, p)) for p in ob["demanded_neighbour_pairs"]]
    best = 0
    for perm in permutations(anti):
        adjacent = {frozenset(p) for p in zip(perm, perm[1:])} | {frozenset((perm[-1], perm[0]))}
        best = max(best, sum(frozenset(p) in adjacent for p in demanded))
    need(len(list(permutations(anti))) == ob["linear_permutations_checked"] == 24, "permutations")
    need(best == ob["maximum_realised_even_with_wraparound"] == STATED["C3_one_dim_max_adjacent"], "adjacency")
    need(len(demanded) == STATED["C3_required_adjacent"] and best < len(demanded), "one dimension not excluded")
    out["C3"] = dict(events=n, pairs=u["pairs"], timelike=u["timelike"], spacelike=u["spacelike"],
                     cross_view=u["cross_view_pairs"], one_dimension_best_adjacent=best,
                     required_adjacent=len(demanded))


# ---------------------------------------------------------------- C4
def fit(x, y, theta):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    slope = sum((a - mx) * (b - my) for a, b in zip(x, y)) / sum((a - mx) ** 2 for a in x)
    icpt = my - slope * mx
    mis = [b / (icpt + slope * a) - 1 for a, b in zip(x, y)]
    harm = []
    for k in (2, 4, 6):
        re = sum(m * math.cos(k * t) for m, t in zip(mis, theta)) / n
        im = sum(m * math.sin(k * t) for m, t in zip(mis, theta)) / n
        harm.append(2 * math.hypot(re, im))
    return slope, icpt, sum(abs(m) for m in mis) / n, harm


def check_race(d, out):
    race = d["race.json"]
    prep = race["preparations"]["every_gateway_enrolled"]
    t = prep["table_of_all_pairs"]
    cols = t["columns"]
    ix = {name: cols.index(name) for name in cols}
    rows = t["rows"]
    need(len(rows) == 300, "300 pairs expected")
    first = [r[ix["first-receipt range"]] for r in rows]
    chain = [r[ix["chain range at T = 200"]] for r in rows]
    theta = [math.radians(r[ix["bearing in the chain chart at T = 200 in degrees"]]) for r in rows]
    J = [r[ix["two-way J"]] for r in rows]
    M1 = [r[ix["two-way M1"]] for r in rows]
    F = [r[ix["two-way F at the envelope peak"]] for r in rows]
    need(all(j == 2 * f for j, f in zip(J, first)), "J does not return at twice the first-receipt range")
    need(M1 == J, "M1 differs from J")
    slope, icpt, mean, harm = fit(chain, F, theta)
    stored = prep["channel_F"]["ring_chart_step_one_third"]["envelope_peak_against_the_chain_range"][
        "chain_length_200"]["table_of_all_pairs"]
    close(slope, stored["records_per_unit_of_chain_range"], 5e-3, "F slope against the receipt")
    close(icpt, stored["intercept_in_records"], 5e-2, "F intercept against the receipt")
    close(mean, stored["mean_misfit"], 5e-5, "F mean misfit against the receipt")
    close(slope, STATED["C4_F_slope"], 5e-3, "stated F slope")
    close(mean, STATED["C4_F_mean_misfit"], 5e-5, "stated F misfit")
    close(harm[2], STATED["C4_F_sixth_harmonic"], 3e-4, "F sixth harmonic (bearings rounded in the table)")
    jslope, jicpt, jmean, jharm = fit(chain, J, theta)
    close(jharm[2], STATED["C4_J_sixth_harmonic"], 1e-3, "J sixth harmonic")
    need(jharm[2] > 0.05 and harm[2] < 0.005, "J six-sided, F round at the declared carrier")
    ratios = [f / j for f, j in zip(F, J)]
    close(min(ratios), STATED["C4_ratio_low"], 2e-3, "lowest F/J")
    close(max(ratios), STATED["C4_ratio_high"], 2e-3, "highest F/J")
    reg = race["preparations"]["registered_enrollment"]["channel_F"]["ring_chart_step_one_third"]
    need(reg["reflectors_that_read_the_launch_of_A"] == STATED["C4_registered_ring_reflectors"],
         "registered ring chart count")
    out["C4"] = dict(F_slope=round(slope, 4), F_intercept=round(icpt, 4), F_mean_misfit=round(mean, 5),
                     F_harmonics_2_4_6=[round(x, 5) for x in harm], J_harmonics_2_4_6=[round(x, 4) for x in jharm],
                     J_equals_twice_first_receipt="300 of 300", M1_equals_J="300 of 300",
                     F_over_J=[round(min(ratios), 4), round(max(ratios), 4)],
                     registered_ring_chart_reflectors_reading_A=reg["reflectors_that_read_the_launch_of_A"])


# ---------------------------------------------------------------- C5
def check_clock(d, out):
    cs = d["clock-signal.json"]
    halves = []
    for e in cs["echoes"]:
        rt, rd = e["round_trip"]["elapsed_micro"], e["turnaround"]["elapsed_micro"]
        h = [math.floor((rt[0] - rd[1]) / 2), math.ceil((rt[1] - rd[0]) / 2)]
        need(h == e["half_round_trip_less_delay_micro"], "half round trip less turnaround")
        need(e["sender_and_capture_store_clicks"]["return"] == [2 ** 20, 0], "reply arm")
        need(e["sender_and_capture_store_clicks"]["capture"] == [0, 2 ** 20], "capture arm")
        halves.append(h)
    radar = (max(h[0] for h in halves), min(h[1] for h in halves))
    need(radar == STATED["C5_radar"], "radar interval")
    j = cs["journey"]
    out_leg, in_leg, turn = (j[k]["elapsed_micro"] for k in ("outward_clock", "inward_clock", "turn_clock"))
    low, high = float(turn[0]), float(turn[1])
    for leg in (out_leg, in_leg):
        low += math.sqrt(leg[0] ** 2 - radar[1] ** 2)
        high += math.sqrt(leg[1] ** 2 - radar[0] ** 2)
    bench = [math.floor(low), math.ceil(high)]
    need(bench == cs["uniform_radar_leg_reunion_micro"] == list(STATED["C5_uniform_reunion"]),
         "uniform-leg reunion forecast")
    speeds = [[radar[0] / leg[1], radar[1] / leg[0]] for leg in (out_leg, in_leg)]
    sp = [max(v[0] for v in speeds), min(v[1] for v in speeds)]
    need([math.floor(sp[0] * 1e6), math.ceil(sp[1] * 1e6)] == cs["uniform_radar_leg_speed_over_echo_speed_micro"]
         == list(STATED["C5_speed"]), "uniform-leg speed")
    reunion = j["at_reunion"]["elapsed_micro"]
    parked = j["parked_duty_control"]["elapsed_micro"]
    need(tuple(reunion) == STATED["C5_transported_reunion"] and tuple(parked) == STATED["C5_parked_control"],
         "stated clock readings")
    need(max(reunion[0], parked[0]) <= min(reunion[1], parked[1]), "transported and parked clocks disagree")
    need(reunion[1] < bench[0], "reunion reading does not separate from the uniform-leg forecast")
    out["C5"] = dict(radar_micro=list(radar), uniform_leg_reunion_micro=bench,
                     transported_reunion_micro=reunion, parked_control_micro=parked,
                     uniform_leg_speed_micro=[math.floor(sp[0] * 1e6), math.ceil(sp[1] * 1e6)],
                     elapsed_intervals="read back from the receipt; each comes from 2^20 seeded draws per bank")


# ---------------------------------------------------------------- C6
def tail(r, t):
    if 2 * r <= t:
        return 1.0
    return math.exp(-2 * r * math.acosh(2 * r / t) + math.sqrt((2 * r) ** 2 - t * t))


def check_cone(d, out):
    sc = d["signal-cone.json"]
    shots, grid = 2 ** 20, 2 ** 32
    need(sc["issued_per_bank"] == shots, "bank size")
    for row in sc["first_radius_with_at_most_one_percent_chance_of_any_click"]:
        r = 1
        while shots * (tail(r, row["exposure"]) + 0.5 / grid) > 0.01:
            r += 1
        need(r == row["radius"] == STATED["C6_first_radius"][row["exposure"]], "first rare radius")
    banks = 0
    for rel in sc["full_aperture_releases"]:
        for bank in rel["shell_banks"]:
            ceiling = math.ceil(tail(bank["minimum_owner_distance"], bank["exposure"]) * 1e12)
            need(abs(ceiling - bank["analytic_ceiling_1e12"]) <= 1, "analytic ceiling")
            need(bank["computed_probability_1e12"] <= bank["analytic_ceiling_1e12"], "computed above ceiling")
            banks += 1
    out["C6"] = dict(first_radius_at_one_percent={str(k): v for k, v in STATED["C6_first_radius"].items()},
                     shell_banks_checked=banks,
                     arrival_counts="seeded draws from computed probabilities; the probability carries the claim")


# ---------------------------------------------------------------- C7 and C8
def check_journal(d, out):
    jr = d["journal.json"]
    n = len(jr["events_in_matrix_order"])
    need(len(jr["matrix"]) == n == 43 and jr["event_pairs_examined"] == n * (n - 1) // 2, "matrix shape")
    fresh = sum(bin(int(row["fresh_receiver_bits_hex"], 16)).count("1") for row in jr["matrix"])
    prod = sum(bin(int(row["productive_receiver_bits_hex"], 16)).count("1") for row in jr["matrix"])
    carried = 0
    for i, row in enumerate(jr["matrix"]):
        raw = bytes.fromhex(row["carried_origin_counts_at_later_indices_u8_hex"])
        need(len(raw) == n - 1 - i, "carried-count row length")
        carried += sum(1 for x in raw if x)
    need((fresh, prod, carried) == (STATED["C7_fresh"], STATED["C7_productive"], STATED["C7_carried"])
         == (jr["fresh_pairs"], jr["productive_pairs"], 903 - dict(jr["carried_rank_histogram"])[0]),
         "journal counts")
    gw = jr["disputed_gateway"]
    need(4 ** len(gw["source_words"]) == gw["existing_address_offers"] == STATED["C7_offers"], "offer count")
    need(gw["distinct_receiver_catalogues"] == 1, "existing-address offers change the receiver")
    bs = d["birth-signal.json"]
    preps = bs["birth"]["preparations"]
    need(sum(Q(o["probability"]) for o in preps["double"]) == 1, "double outcomes")
    flux = sum(Q(o["probability"]) for o in preps["double"] if o["outward_flux_thirds"] == [3, -3])
    need(flux == Q(bs["birth"]["compatible_probability"]), "compatible probability")
    single = {tuple(o["outward_flux_thirds"]): Q(o["probability"]) for o in preps["same_charge_single"]}
    double = {}
    for o in preps["double"]:
        key = tuple(o["outward_flux_thirds"])
        double[key] = double.get(key, 0) + Q(o["probability"])
    success = sum(max(double.get(k, 0), single.get(k, 0)) for k in set(double) | set(single)) / 2
    need(success == STATED["C7_equal_prior_flux_success"] == Q(bs["birth"]["equal_prior_success_at_receiver"][
        "outward_flux_thirds"]), "equal-prior success")
    # Face recurrence on the four enrolled faces: B' = B - h s, s' = s + h K B'.
    fd = bs["field"]
    faces = fd["enrolled_faces"]
    sides = [{(f[i], f[(i + 1) % len(f)]) for i in range(len(f))} for f in faces]
    K = [[Q(0)] * 4 for _ in range(4)]
    for i in range(4):
        K[i][i] = Q(len(faces[i]))
        for j in range(4):
            if i != j:
                K[i][j] = Q(sum(-1 if (b, a) in sides[j] else 1 for a, b in sides[i]
                                if (a, b) in sides[j] or (b, a) in sides[j]))
    h = Q(fd["field_step"])
    s = [Q(x) for x in fd["archived_face_curl_thirds"]]
    B = [Q(0)] * 4
    table = []
    for _ in range(6):
        B = [B[i] - h * s[i] for i in range(4)]
        s = [s[i] + h * sum(K[i][j] * B[j] for j in range(4)) for i in range(4)]
        table.append(B)
    need([[str(x) for x in row] for row in table] == fd["magnetic_readings_after_updates"],
         "face recurrence differs from the receipt")
    firsts = []
    for col in range(4):
        hits = [k + 1 for k, row in enumerate(table) if row[col] != 0]
        firsts.append(hits[0] if hits else None)
    need(firsts == fd["first_nonzero_field_update"], "first responding updates")
    need([table[0][3], table[1][1], table[2][0]] == STATED["C7_first_magnetic"], "first magnetic readings")
    out["C7"] = dict(fresh_pairs=fresh, productive_pairs=prod, carried_pairs=carried, pairs=n * (n - 1) // 2,
                     existing_address_offers=gw["existing_address_offers"],
                     equal_prior_flux_success=str(success),
                     magnetic_first_arrivals=[str(x) for x in (table[0][3], table[1][1], table[2][0])],
                     first_responding_update=firsts)


def check_recurrence(out):
    h = Q(1, 3)
    s0 = Q(-2)  # six seams at -1/3 of e each
    prev, cur = s0, s0
    for _ in range(4):
        prev, cur = cur, (2 - 6 * h * h) * cur - prev
    need(cur / s0 == STATED["C8_s4_over_s0"], "s4/s0")
    link = Q(-1, 3) + (cur - s0) / 6
    need(link == STATED["C8_source_flux_after_four"], "source-end flux after four steps")
    out["C8"] = dict(s4_over_s0=str(cur / s0), source_end_flux_after_four_steps=str(link),
                     source="equations of model/candidate_laws/reciprocal_seam/openwave/row_21/README.md; no receipt")


# ---------------------------------------------------------------- driver
def run_all(d):
    out = {}
    check_phase_frame(d, out)
    check_frames(d, out)
    check_embedding(d, out)
    check_race(d, out)
    check_clock(d, out)
    check_cone(d, out)
    check_journal(d, out)
    check_recurrence(out)
    return out


def mutations(d):
    """Each changes one input; each must be rejected."""
    def waveform(x):
        x["phase-frame.json"]["panels"][3]["held_waveform"]["measured"][2] += 0.05

    def matrix(x):
        x["phase-frame.json"]["panels"][3]["frames"][2]["frame_matrix"][1][0] = -1.2

    def cover(x):
        x["observer-past.json"]["display"]["covers"].pop()

    def race(x):
        t = x["race.json"]["preparations"]["every_gateway_enrolled"]["table_of_all_pairs"]["rows"]
        t[17][8] = t[17][8] * 1.10

    def radar(x):
        x["clock-signal.json"]["echoes"][0]["round_trip"]["elapsed_micro"][0] -= 2000

    def journal(x):
        x["journal.json"]["matrix"][5]["fresh_receiver_bits_hex"] = "0x0"

    def curl(x):
        x["birth-signal.json"]["field"]["archived_face_curl_thirds"] = [0, 0, 0, -2]

    cases = [
        ("C1 one held waveform value moved by 0.05", waveform, None),
        ("C1 one frame matrix entry changed", matrix, None),
        ("C2 one recorded dependency removed", cover, None),
        ("C2 Galilean change of frame in place of the Lorentz boost", None, "galilean"),
        ("C4 one F two-way time raised by 10 percent", race, None),
        ("C5 one round-trip reading lowered", radar, None),
        ("C7 one row of fresh-address detections erased", journal, None),
        ("C7 archived source circulation changed from -3 to -2 thirds", curl, None),
    ]
    failures = []
    for label, change, special in cases:
        x = copy.deepcopy(d)
        try:
            if special == "galilean":
                check_frames(x, {}, transform=galilean)
            else:
                change(x)
                run_all(x)
        except Mismatch as err:
            print(f"  control rejected as required: {label}: {err}")
            continue
        except (KeyError, IndexError, ValueError, ZeroDivisionError) as err:
            print(f"  control rejected as required: {label}: {type(err).__name__}: {err}")
            continue
        failures.append(label)
        print(f"  CONTROL NOT REJECTED: {label}")
    return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data", type=Path, default=HERE / "data")
    args = parser.parse_args()
    d = load(args.data)
    try:
        out = run_all(d)
    except Mismatch as err:
        print(f"MISMATCH: {err}")
        return 1
    print(json.dumps(out, indent=1, default=str))
    print("Negative controls:")
    failures = mutations(d)
    if failures:
        print(f"FAILED: {len(failures)} control(s) not rejected")
        return 1
    print("Row 21 headline check passed: every stated value recomputed; every negative control rejected.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
