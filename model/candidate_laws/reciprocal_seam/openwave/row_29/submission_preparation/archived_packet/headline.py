"""Bounded offline check of the OpenWave row 29 package on Reciprocal Seam.

Run from the repository root:

    python3 -I -B openwave/29/headline.py

Python 3.10 or later, standard library only. The script reads the receipts copied
into openwave/29/data/, recomputes the headline numbers from the rawest entries the
receipts hold, compares them with the values the package states and exits nonzero on
any mismatch. It imports nothing from the research code and makes no network call.

Several numbers can only be read back from stored summaries, because the receipts keep
counts of disagreements and ranks, and no individual field reading. Those are marked
"read back" in the output. Everything else is recomputed here.

Negative controls at the end change one input in a copy of the data and require the
check to reject it.
"""

import cmath
import copy
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
FILES = ("wave-clock.json", "finite-pulse.json", "camera-pulse.json", "wave-observability.json",
         "pulse-identification.json", "wave-ranging.json", "screen-field.json", "paired-wavefront.json",
         "polarization-channels.json", "race.json", "independent-check.json")
STEP = F(1, 3)  # declared face step h of the field update


class Mismatch(Exception):
    pass


def need(condition, message):
    if not condition:
        raise Mismatch(message)


def load():
    return {name: json.loads((DATA / name).read_text()) for name in FILES}


# ---------------------------------------------------------------- neutral range and held field

def neutral_range(clock):
    nr = clock["neutral_range"]
    kernel = {(a, b): c for a, b, c in nr["two_contact_kernel_counts"]}
    need(sum(kernel.values()) == 9, "two-contact kernel does not hold nine bookings")
    need(kernel.get((0, 0)) == 3 and len(kernel) == 7, "two-contact kernel lacks three returns and six endpoints")
    # One complete owner on each camera: the nine recorded endpoints reproduce the kernel.
    for camera in ("archived_enrollment", "all_gateway_rebooking"):
        rows = nr["owner_bookings"][camera]["first_complete_owner_measurements"]
        counts = {}
        for _path, _end, offset in rows:
            counts[tuple(offset)] = counts.get(tuple(offset), 0) + 1
        need(counts == kernel, f"first complete owner on {camera} differs from the kernel")
    mean = [sum(F(c, 9) * r[i] for r, c in kernel.items()) for i in (0, 1)]
    need(mean == [0, 0], "neutral mark drifts")
    sigma = [[sum(F(c, 9) * r[i] * r[j] for r, c in kernel.items()) for j in (0, 1)] for i in (0, 1)]
    need(sigma == [[F(4, 9), F(-2, 9)], [F(-2, 9), F(4, 9)]], "covariance is not (2/9) Q")
    need([[F(x) for x in row] for row in nr["two_contact_covariance"]] == sigma, "stored covariance differs")
    det = sigma[0][0] * sigma[1][1] - sigma[0][1] * sigma[1][0]
    inverse = [[sigma[1][1] / det, -sigma[0][1] / det], [-sigma[1][0] / det, sigma[0][0] / det]]
    need(inverse == [[3, F(3, 2)], [F(3, 2), 3]], "range tensor differs")
    need([[F(x) for x in row] for row in nr["range_tensor_inverse_covariance"]] == inverse,
         "stored range tensor differs")
    # Separate instrument: the first magnetic impulse of a unit charged circuit is 9(P - I) e0.
    impulse = {(a, b): F(v) for a, b, v in clock["tangent"]["signed_first_magnetic_impulse"]}
    predicted = {r: 9 * F(c, 9) - (9 if r == (0, 0) else 0) for r, c in kernel.items()}
    need(impulse == predicted, "first magnetic impulse differs from 9(P - I) e0")
    need([[F(x) for x in row] for row in clock["tangent"]["small_momentum_quadratic_form"]]
         == [[F(9, 2) * s for s in row] for row in sigma], "small-momentum form is not (9/2) Sigma")
    return kernel, sigma, inverse


def held_readings(clock):
    cams = clock["neutral_range"]["finite_camera"]
    totals = {}
    for camera, faces_expected in (("archived_enrollment", 188), ("all_gateway_rebooking", 396)):
        cam = cams[camera]
        need(cam["faces"] == faces_expected, f"{camera}: face count differs")
        need(cam["held_values_per_corner"] == 6 * cam["faces"], f"{camera}: held values are not six waits per face")
        need(cam["words_per_corner"] == 9 * cam["faces"], f"{camera}: bookings are not nine per face")
        need(len(cam["corners"]) == 6, f"{camera}: not all six corner conventions")
        for corner in cam["corners"]:
            need(corner["held_disagreements"]["with_missing_returns"] == [0] * 6,
                 f"{camera}: corner {corner['corner_offset']} misses a held reading")
            need(corner["owners_with_missing_return"] == corner["missing_return_words"],
                 f"{camera}: missing returns are not one per owner")
            if corner["missing_return_words"] == 0:
                need(corner["held_disagreements"]["direct"] == [0] * 6, "direct reader differs without a missing return")
        totals[camera] = cam["held_values_per_corner"]
        front = cam["paired_mark_and_wave_front"]
        need(sum(front["first_changes_per_field_update"]) == front["remote_first_changes"],
             f"{camera}: first changes do not sum to the remote faces")
        need(len(front["first_changes_per_field_update"]) == front["last_first_update"],
             f"{camera}: last first update differs")
    arch = cams["archived_enrollment"]
    # The changed reader: without the missing-return term every corner convention mispredicts on the archived opening.
    need(all(sum(c["held_disagreements"]["direct"]) > 0 for c in arch["corners"]),
         "ignoring missing returns does not fail on every archived corner")
    need(arch["paired_mark_and_wave_front"]["unreached_faces"] == 85, "archived silent faces differ")
    out = {"held_archived": totals["archived_enrollment"], "held_rebooked": totals["all_gateway_rebooking"],
           "held_total": sum(totals.values()),
           "archived_remote_first_changes": arch["paired_mark_and_wave_front"]["remote_first_changes"],
           "rebooked_remote_first_changes": cams["all_gateway_rebooking"]["paired_mark_and_wave_front"]["remote_first_changes"]}
    nb = clock["neutral_range"]["owner_bookings"]
    out["complete_neighbourhoods_read_back"] = [nb["archived_enrollment"]["owners_with_nine_bookings"],
                                                nb["all_gateway_rebooking"]["owners_with_nine_bookings"]]
    need(clock["neutral_range"]["held_whole_torus_magnetic_readings"] == 81 * 6, "periodic held readings differ")
    return out


# ---------------------------------------------------------------- speeds

def speeds(clock, inverse):
    h2 = STEP * STEP
    need(F(clock["tangent"]["all_momenta_group_bound"]["sharp_squared_metric_speed"]) == h2,
         "metric speed bound is not h squared")
    wave = F(9, 2) * h2  # Sigma^-1 = (9/2) Q^-1, one field update per reference interval
    need(clock["paired_first_changes"]["field_updates_per_reference_interval"] == 1, "calendar differs")
    need(F(clock["neutral_range"]["sharp_squared_wavepacket_speed_per_interval"]) == wave, "wave speed differs")
    tags = {}
    for direction in clock["tangent"]["directions"]:
        dx, dy = direction["primitive_displacement"]
        span = inverse[0][0] * dx * dx + 2 * inverse[0][1] * dx * dy + inverse[1][1] * dy * dy
        for trial in direction["trials"]:
            stock = [s for _, s in trial["signed_magnetic_and_terminal_stock"]]
            arrival = stock.index(4) + 1
            need(F(trial["source_hand"]["reference_intervals"]) == arrival, "tag arrival interval differs")
            speed = span / (arrival * arrival)
            need(F(trial["wave_group_to_marker_speed_squared"]) == wave / speed, "tag ratio differs")
            tags[(dx, dy, trial["appointments_between_exchanges"])] = speed
    one = [tags[(1, -1, 1)], tags[(1, 1, 1)]]
    alt = [tags[(1, -1, 2)], tags[(1, 1, 2)]]
    need(one == [F(3, 4), F(9, 16)], "one-exchange tag speeds differ")
    need([F(x) for x in clock["neutral_range"]["directed_marker_squared_speeds_per_interval"]] == one,
         "stored tag speeds differ")
    need(all(s > wave for s in one) and all(s < wave for s in alt), "calendar ordering differs")
    return {"wave_squared": wave, "tags_one_exchange": one, "tags_alternate": alt}


def rank49_race(clock):
    race = clock["rank_49_race"]
    floors = race["absolute_wave_floors"]
    counts = {f: {} for f in floors}
    for rec in race["receivers"]:
        tag = rec["marker_arrival"]
        for f, first in zip(floors, rec["wave_arrivals"]):
            order = ("quiet" if first is None else "wave_first" if first < tag
                     else "marker_first" if tag < first else "tied")
            counts[f][order] = counts[f].get(order, 0) + 1
    need(counts == race["order_counts"], "rank-49 order counts differ")
    face20 = next(r for r in race["receivers"] if r["face"] == 20)
    need(face20["wave_arrivals"] == [4, 4, 13, None] and face20["marker_arrival"] == 8, "face 20 timings differ")
    return {"receivers": len(race["receivers"]), "order_counts": counts}


# ---------------------------------------------------------------- finite pulse and screen channel

def finite_pulse(pulse):
    for chart, first_values in (("level_1_sphere", ("-1/9", "1/81")), ("level_202_slice", ("-1/9", "1/81"))):
        rec = pulse[chart]
        need(rec["matter_changed_after_release"] is False, f"{chart}: matter moved after release")
        for receiver, value in zip(rec["receivers"], first_values):
            series = [F(x) for x in receiver["loop_minus_parked_in_e"]]
            first = next(i for i, x in enumerate(series) if x != 0)
            need(first == receiver["first_nonzero_step"] and series[first] == F(value),
                 f"{chart}: first reading differs")
            need(receiver["curl_off"] == "0" and receiver["reverse_loop_sign"] == -1, f"{chart}: control differs")
            need(len(series) == 7, f"{chart}: not six free steps")
    modes = pulse["regular_tangent_modes"]["modes"]
    for mode in modes:
        lam = F(mode["face_boundary_eigenvalue"])
        need(F(mode["cosine_per_step"]) == 1 - STEP * STEP * lam / 2, "dispersion cosine differs")
        need(mode["propagating_electric_rank"] == (0 if mode["momentum_quarter_turns"] == [0, 0] else 1),
             "electric channel rank differs (read back)")
    c1 = F(pulse["regular_tangent_modes"]["double_momentum_control"]["first_cosine"])
    linear = 2 * c1 * c1 - 1
    need(linear == F(pulse["regular_tangent_modes"]["double_momentum_control"]["second_cosine_if_linear_frequency"])
         == F(17, 81), "linear-frequency control differs")
    return {"modes": len(modes), "nonzero_rank_one": sum(m["propagating_electric_rank"] == 1 for m in modes)}


def screen_field(screen, sigma):
    q = [[F(9, 2) * x for x in row] for row in sigma]
    axes = ((1, 0), (0, 1), (1, -1))
    need(q == [[sum(a[i] * a[j] for a in axes) for j in (0, 1)] for i in (0, 1)], "Q is not A^T A")
    qf = [[float(x) for x in row] for row in q]
    rec = screen["local_transfer"]
    offsets = rec["source_offsets"]
    transfer = rec["signed_transfer_rows"]
    need(all(sum(row) == 0 for row in transfer), "unpaired transfer row")
    need(transfer[:3] == [[3 * ((r == [0, 0]) - (r == list(a))) for r in offsets] for a in axes],
         "electric transfer rows differ")
    det = qf[0][0] * qf[1][1] - qf[0][1] * qf[1][0]
    qinv = [[qf[1][1] / det, -qf[0][1] / det], [-qf[1][0] / det, qf[0][0] / det]]
    worst = [0.0, 0.0, 0.0]
    admitted = 0
    for p in range(-4, 5):
        for s in range(-4, 5):
            k = (math.pi / 24 * p, math.pi / 24 * s)
            rr = sum(k[i] * qf[i][j] * k[j] for i in (0, 1) for j in (0, 1))
            if not 0 < rr <= 1:
                continue
            admitted += 1
            r = math.sqrt(rr)
            d = (k[0] / r, k[1] / r)
            phases = [o[0] * k[0] + o[1] * k[1] for o in offsets]
            chords = [(o[0] * d[0] + o[1] * d[1]) * (math.sin(ph / 2) / (ph / 2) if ph else 1.0)
                      for o, ph in zip(offsets, phases)]
            weights = [1j * cmath.exp(0.5j * ph) * c for ph, c in zip(phases, chords)]
            values = [sum(t * w for t, w in zip(row, weights)) for row in transfer]
            electric, magnetic = values[:3], values[3]
            mid = [1j * cmath.exp(-0.5j * (a[0] * k[0] + a[1] * k[1])) * e / 3 for a, e in zip(axes, electric)]
            need(max(abs(m.imag) for m in mid) < 1e-12 and abs(magnetic.imag) < 1e-12, "unpaired phases")
            rhs = [sum(a[i] * m.real for a, m in zip(axes, mid)) for i in (0, 1)]
            g = [qinv[0][0] * rhs[0] + qinv[0][1] * rhs[1], qinv[1][0] * rhs[0] + qinv[1][1] * rhs[1]]
            t = (-g[1], g[0])
            tq = t[0] * (qinv[0][0] * t[0] + qinv[0][1] * t[1]) + t[1] * (qinv[1][0] * t[0] + qinv[1][1] * t[1])
            longitudinal = abs(d[0] * t[0] + d[1] * t[1]) / math.sqrt(tq)
            ratio = math.sqrt(sum(x * c * c for x, c in zip(transfer[3], chords)) / 2)
            arg = float(STEP) * r * ratio / 2
            loss = 1 - ratio * (math.asin(arg) / arg if arg else 1.0)
            diff = (g[0] - d[0], g[1] - d[1])
            gerr = math.sqrt(sum(diff[i] * qf[i][j] * diff[j] for i in (0, 1) for j in (0, 1)))
            tol = 2e-13
            need(-tol <= loss <= rr / 24 + tol and gerr <= rr / 24 + tol and longitudinal <= rr / (24 - rr) + tol,
                 "finite transverse or dispersion bound fails")
            worst = [max(worst[0], loss), max(worst[1], longitudinal), max(worst[2], gerr)]
    stored = screen["grid"]
    need(admitted == stored["admitted"] == 74, "admitted momenta differ")
    m = stored["maximum_over_admitted"]
    for got, key in zip(worst, ("relative_frequency_loss", "longitudinal_fraction", "relative_gradient_error")):
        need(abs(got - m[key]) <= 1e-9 * max(1.0, abs(m[key])) + 1e-10, f"{key} differs")
    return {"admitted": admitted, "max_frequency_loss": worst[0], "max_longitudinal_fraction": worst[1]}


def second_response(paired, channels):
    def symbol(p, q):
        return 6 - 2 * math.cos(p) - 2 * math.cos(q) - 2 * math.cos(p - q)

    for p, q in ((math.pi, math.pi / 3), (math.pi, 2 * math.pi / 3)):
        need(abs(symbol(p, q) - 8) < 1e-12, "paired carriers differ in frequency")
        grad = (2 * math.sin(p) + 2 * math.sin(p - q), 2 * math.sin(q) - 2 * math.sin(p - q))
        need(abs(grad[0] - math.sqrt(3)) < 1e-12 and abs(grad[1]) < 1e-12, "paired carriers differ in gradient")
    spec = paired["spectrum"]
    need(F(spec["cosine_per_field_step"]) == 1 - STEP * STEP * 8 / 2 == F(5, 9), "paired cosine differs")
    folded = [round(symbol(0, 2 * math.pi * j / 6)) for j in range(6)]
    need(folded == spec["curl_eigenvalues_at_zero_axial_phase"] == [0, 2, 6, 8, 6, 2], "folded spectrum differs")
    arm = channels["booked_three_arm_opening"]
    dets = []
    for shell in arm["first_independent_pulse_readings"]:
        (a, b), (c, d) = [[F(x) for x in row] for row in shell["launch_by_receiver_contrast"]]
        need(a * d - b * c == F(shell["determinant"]), "three-arm determinant differs")
        dets.append(a * d - b * c)
    need(dets[-1] == F(1, 3 ** 19) == F(1, 1162261467), "seventh-shell determinant differs")
    sums = arm["radial_phase_on_native_screen_translations"]["possible_phase_sums_modulo_one_turn_by_mode"]
    need(all(0 not in mode for mode in sums) and len(sums) == 7, "a radial mode passes the common-momentum test")
    return {"seventh_shell_determinant": dets[-1], "radial_modes_failing_common_momentum": len(sums),
            "folded_spectrum": folded}


# ---------------------------------------------------------------- receivers, identification, ruler

def receivers(camera, observe, ident):
    rows = camera["receivers"]
    reached = [r for r in rows if r[1] is not None]
    need(len(rows) == 188 and len(reached) == 103, "camera pulse does not reach 103 of 188 faces")
    need(max(r[1] for r in reached) == 16, "last first reading differs")
    need(sum(r[3] is not None for r in rows) == 78, "faces above 1/100 differ")
    arrays = {tuple(a["receiver_faces"]): a for a in observe["arrays"]}
    three = arrays[(19, 30, 86)]
    need(three["zero_initial_magnetic"] == {"rank": 103, "sufficient_steps": 35}, "three-receiver rank differs (read back)")
    need(three["arbitrary_free_phase"] == {"rank": 206, "sufficient_steps": 70}, "general-history rank differs (read back)")
    need(observe["known_reference_updates_with_launch_read"] == {"zero_initial_magnetic": 34, "arbitrary_free_phase": 69},
         "known-reference windows differ (read back)")
    short = observe["three_receiver_shorter_windows"]["zero_initial_magnetic"]
    need(3 * short["steps"] == short["scalar_readings"] < short["unknowns"] == 103, "shorter window is not deficient")
    need(all(len(a["receiver_faces"]) == 3 or a["blind_eigenvalues"] for a in observe["arrays"]),
         "a smaller array sees every mode")
    need(ident["candidate_launches"] == 2 * len(reached) + 1 == 207, "source library differs")
    panel = next(p for p in ident["panels"] if p["updates"] == 140 and p["threshold"] == "1/9")
    need(panel["uniquely_identified"] == 207 and panel["global_minimum_distance"] == 18, "140-update panel differs")
    need(panel["guaranteed_correctable_reports"] == (panel["global_minimum_distance"] - 1) // 2 == 8,
         "correction radius differs")
    p70 = next(p for p in ident["panels"] if p["updates"] == 70 and p["threshold"] == "1/9")
    need(p70["uniquely_identified"] == 207, "70-update panel differs (read back)")
    bounded = ident["bounded_comparison_errors"]["panels"][0]
    need(bounded["absolute_contrast_error"] == "1/1000" and bounded["uncertainty_aware_correction_radius"] == 8
         and (bounded["minimum_disjoint_reports_between_sources"] - 1) // 2 == 8, "1/1000 error panel differs")
    trials = ident["native_launches_and_held_decoding"]["decoded_trials"]
    need(all(t["decoded"] == ("+" if t["orientation"] > 0 else "-") + str(t["sender"]) for t in trials),
         "a native trial is decoded wrongly")
    return {"faces_reached": len(reached), "faces_silent": len(rows) - len(reached), "library": 207,
            "minimum_distance": 18, "correctable_reports": 8, "native_trials_decoded": len(trials)}


def psd3(g):
    minors = [g[0][0], g[1][1], g[2][2],
              g[0][0] * g[1][1] - g[0][1] * g[1][0], g[0][0] * g[2][2] - g[0][2] * g[2][0],
              g[1][1] * g[2][2] - g[1][2] * g[2][1],
              g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1]) - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0])
              + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0])]
    return all(m >= 0 for m in minors)


def ruler(ranging):
    tripods = ranging["tripods"]
    floors = ranging["absolute_magnetic_floors"]
    need(len(tripods) == 46, "tripod count differs")
    gram, completion = {f: {} for f in floors}, {f: {} for f in floors}
    window = ranging["free_ticks"]
    for t in tripods:
        for f, ticks in zip(floors, t["first_ticks_by_floor"]):
            if None in ticks:
                gram[f]["missed"] = gram[f].get("missed", 0) + 1
                oa, ob, oc, ab, ac, bc = ticks
                legs = {(0, 1): ab, (0, 2): ac, (1, 2): bc}
                center = (oa, ob, oc)
                # Triangle inequality through the centre bounds a silent leaf pair by the two centre delays.
                excluded = any(v is None and center[i] is not None and center[j] is not None
                               and center[i] + center[j] < window for (i, j), v in legs.items())
                need(excluded, "a missed tripod is not excluded by the triangle inequality")
                completion[f]["incompatible"] = completion[f].get("incompatible", 0) + 1
                continue
            d = [F(x) for x in ticks]
            o = d[:3]
            leaf = {(0, 1): d[3], (0, 2): d[4], (1, 2): d[5]}
            g = [[o[i] * o[i] if i == j else (o[i] ** 2 + o[j] ** 2 - leaf[(min(i, j), max(i, j))] ** 2) / 2
                  for j in range(3)] for i in range(3)]
            key = "compatible" if psd3(g) else "incompatible"
            gram[f][key] = gram[f].get(key, 0) + 1
            completion[f][key] = completion[f].get(key, 0) + 1
    need(gram == ranging["euclidean_gram_counts"], "Euclidean Gram counts differ")
    need(completion == ranging["euclidean_completion_counts"], "Euclidean completion counts differ")
    ideal = (3 * math.sqrt(3) - 5) / 2
    need(abs(ideal - (2 - math.sqrt(3)) / (1 + math.sqrt(3))) < 1e-15, "ideal error identity fails")
    need(ranging["ideal_six_range_error"][0]["minimum_common_absolute_error"] == "-5/2 + 3*sqrt(3)/2",
         "stored ideal error differs")
    return {"tripods": 46, "missed_at_floor_1": gram["1"]["missed"], "ideal_error": ideal}


# ---------------------------------------------------------------- signal race (the limiting-speed comparison)

def signal_race(race, check):
    control = race["preparations"]["every_gateway_enrolled"]
    table = control["table_of_all_pairs"]
    cols = table["columns"]
    x_i, j_i, m_i = cols.index("chain range at T = 200"), cols.index("two-way J"), cols.index("two-way M1")
    f_i, z_i = cols.index("two-way F at the envelope peak"), cols.index("two-way F first nonzero")
    rows = table["rows"]
    need(len(rows) == 300, "control table does not hold 300 pairs")
    xs, ys = [r[x_i] for r in rows], [r[f_i] for r in rows]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    intercept = my - slope * mx
    misfit = sum(abs(y / (intercept + slope * x) - 1) for x, y in zip(xs, ys)) / n
    stored = control["channel_F"]["ring_chart_step_one_third"]["envelope_peak_against_the_chain_range"][
        "chain_length_200"]["table_of_all_pairs"]
    need(abs(slope - stored["records_per_unit_of_chain_range"]) < 2e-3, "control slope differs")
    need(abs(intercept - stored["intercept_in_records"]) < 2e-2, "control intercept differs")
    need(abs(misfit - stored["mean_misfit"]) < 1e-4, "control mean misfit differs")
    order = sum(r[z_i] < r[j_i] == r[m_i] < r[f_i] < 2 * r[m_i] for r in rows)
    need(order == 299, "declared-calendar order differs")
    registered = race["preparations"]["registered_enrollment"]
    ring = registered["channel_F"]["ring_chart_step_one_third"]
    need(ring["reflectors_that_read_the_launch_of_A"] == 0, "ring-chart pulse reaches a reflector")
    need(ring["pairs_with_a_reading_both_ways"] == "26 of 300", "ring-chart pairs differ (read back)")
    ind = check["registered_enrollment"]
    need(ind["ring_chart"]["clusters_of_faces_that_share_a_seam"] == 1153 and
         ind["ring_chart"]["sizes_of_the_clusters_of_the_faces_of_A"] == [1], "ring-chart clusters differ (read back)")
    simple = ind["simple_face_chart"]["two_way_time_against_the_chain_range_at_T_200_all_pairs"][
        "envelope peak, carrier of 16 records, window of 8"]
    need(simple["pairs"] == 261 and abs(simple["mean_misfit"] - 0.2512) < 1e-9, "simple-face misfit differs (read back)")
    return {"control_slope": slope, "control_intercept": intercept, "control_mean_misfit": misfit,
            "declared_calendar_order_pairs": order, "ring_chart_reflectors": 0,
            "simple_face_mean_misfit": simple["mean_misfit"]}


# ---------------------------------------------------------------- driver

def evaluate(data):
    clock = data["wave-clock.json"]
    _, sigma, inverse = neutral_range(clock)
    out = {"held": held_readings(clock), "speeds": speeds(clock, inverse), "rank49": rank49_race(clock),
           "pulse": finite_pulse(data["finite-pulse.json"]),
           "screen": screen_field(data["screen-field.json"], sigma),
           "second_response": second_response(data["paired-wavefront.json"], data["polarization-channels.json"]),
           "receivers": receivers(data["camera-pulse.json"], data["wave-observability.json"],
                                  data["pulse-identification.json"]),
           "ruler": ruler(data["wave-ranging.json"]),
           "race": signal_race(data["race.json"], data["independent-check.json"])}
    need(out["held"]["held_total"] == 3504, "held magnetic readings are not 3,504")
    return out


def mutations(data):
    """Each changed input must be rejected."""
    cases = []

    def case(label, edit):
        changed = copy.deepcopy(data)
        edit(changed)
        try:
            evaluate(changed)
        except Mismatch as exc:
            cases.append((label, str(exc)))
            return
        raise Mismatch(f"negative control accepted: {label}")

    def held(d):
        d["wave-clock.json"]["neutral_range"]["finite_camera"]["all_gateway_rebooking"]["corners"][2][
            "held_disagreements"]["with_missing_returns"][4] = 1
    case("one held magnetic reading mispredicted on the rebooked opening", held)

    def kernel(d):
        rows = d["wave-clock.json"]["neutral_range"]["two_contact_kernel_counts"]
        rows[3][2], rows[0][2] = 2, 2
    case("one neutral return moved to an endpoint", kernel)

    def tag(d):
        d["wave-clock.json"]["tangent"]["directions"][0]["trials"][0]["signed_magnetic_and_terminal_stock"].insert(
            0, ["0", 0])
    case("tag arrives one reference interval later", tag)

    def transfer(d):
        d["screen-field.json"]["local_transfer"]["signed_transfer_rows"][3][1] = 2
        d["screen-field.json"]["local_transfer"]["signed_transfer_rows"][3][0] = -7
    case("magnetic transfer row changed", transfer)

    def race(d):
        d["race.json"]["preparations"]["every_gateway_enrolled"]["table_of_all_pairs"]["rows"][0][8] = 60.0
    case("one control two-way time changed", race)
    return cases


def main():
    data = load()
    try:
        out = evaluate(data)
        controls = mutations(data)
    except Mismatch as exc:
        print(f"MISMATCH: {exc}")
        return 1
    h, s, r = out["held"], out["speeds"], out["race"]
    lines = [
        f"held magnetic readings predicted from neutral bookings: {h['held_archived']} + {h['held_rebooked']} = {h['held_total']} (disagreement counts read back)",
        f"complete two-contact neighbourhoods: {h['complete_neighbourhoods_read_back'][0]} enrolled, {h['complete_neighbourhoods_read_back'][1]} rebooked (read back)",
        "neutral covariance Sigma = (2/9) Q; first magnetic impulse = 9(P - I) e0: recomputed",
        f"remote first changes paired with the neutral tag: {h['archived_remote_first_changes']} enrolled, {h['rebooked_remote_first_changes']} rebooked",
        f"limiting group speed squared of the screen wave: {s['wave_squared']}",
        f"directed tag speeds squared, one exchange per appointment: {s['tags_one_exchange'][0]}, {s['tags_one_exchange'][1]}",
        f"directed tag speeds squared, alternate appointments: {s['tags_alternate'][0]}, {s['tags_alternate'][1]}",
        f"rank-49 race over {out['rank49']['receivers']} receivers: {out['rank49']['order_counts']}",
        f"regular tangent modes: {out['pulse']['nonzero_rank_one']} of {out['pulse']['modes']} carry rank one (read back), cosines recomputed",
        f"screen field: {out['screen']['admitted']} momenta, max frequency loss {out['screen']['max_frequency_loss']:.4%}, max longitudinal fraction {out['screen']['max_longitudinal_fraction']:.5%}",
        f"three-arm opening: seventh-shell determinant {out['second_response']['seventh_shell_determinant']}; {out['second_response']['radial_modes_failing_common_momentum']} of 7 radial modes fail the common-momentum test",
        f"camera pulse: {out['receivers']['faces_reached']} of 188 faces reached, {out['receivers']['faces_silent']} silent",
        f"three receivers identify {out['receivers']['library']} preparations at threshold 1/9 in 140 updates; minimum distance {out['receivers']['minimum_distance']}, {out['receivers']['correctable_reports']} wrong reports corrected",
        f"ruler: {out['ruler']['tripods']} tripods reject a Euclidean ruler; {out['ruler']['missed_at_floor_1']} with missing arrivals at floor 1; ideal error {out['ruler']['ideal_error']:.4f} updates",
        f"signal race control: slope {r['control_slope']:.4f}, intercept {r['control_intercept']:.4f}, mean misfit {r['control_mean_misfit']:.2%}; order F_first < J = M1 < F_peak < M2 in {r['declared_calendar_order_pairs']} of 300 pairs",
        f"registered enrollment: ring-chart pulse read by {r['ring_chart_reflectors']} of 24 reflectors; simple-face chart mean misfit {r['simple_face_mean_misfit']:.2%} (read back)",
    ]
    for line in lines:
        print(line)
    for label, reason in controls:
        print(f"negative control rejected: {label}: {reason}")
    print("OK: every stated headline number agrees with the receipts.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
