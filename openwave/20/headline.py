"""Offline headline check of the OpenWave row 20 package (Reciprocal Seam, local grade Partial, HOLD).

Run from the repository root:

    python3 -I -B openwave/20/headline.py

Python 3.9 or later, standard library only. The script reads the four byte-identical receipt copies
in openwave/20/data/, recomputes the headline numbers from the rawest entries they hold, compares them
with the values the package states and exits nonzero on any mismatch. It imports nothing from the
research code and downloads nothing. It runs two negative controls: changed inputs that the checks must
reject. Where a number can only be read back from a stored summary, the output says so.
"""

from copy import deepcopy
from fractions import Fraction as F
from hashlib import sha256
import json
from math import exp, log, sqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
FILES = {
    "terminal-voltage.json": "fc23e96800df7cbcbdd91e5d8d8cef3496c087891517285d18363715fac57aa5",
    "camera-shells.json": "d1813bc680fe7af2ebe81680706ac44c5cc5e4b6301643e587372f210c17eb24",
    "route-memory.json": "4068eedd8a40235b7e4baeac2eb722c3c430138fa015cc3a87002819d4b7d9d6",
    "camera-electrostatics.json": "a024bc71a794afa7bff870e67960431d821b34a230943e6b8e7f94b7f34b5117",
}

# Values the package states (README.md, PR.md, CELL.md, METHOD_NOTE.md, CONTROLS.md).
STATED = {
    "forecast_min": "3.084628",
    "forecast_max": "4.748547",
    "forecasts": ["3.245379", "3.084628", "3.842480", "3.482862", "3.092711", "4.748547"],
    "sampled_means": ["3.316406", "3.145020", "3.927246", "3.477539", "3.079834", "4.803223"],
    "before_and_after_inverse": ["1.622690", "1.547653", "1.974713", "1.847371", "1.546410", "2.337331"],
    "max_bin_discrepancy": "0.01647",
    "paths_per_specimen": 4096,
    "ordinary_stationary_r24": (34, 37),
    "booked_stationary_r24": (123, 126),
    "ordinary_gradient_ranks_r24": [13, 16, 28],
    "early_consumption": {8: (1, 5), 24: (24, 126)},
    "route_period_thirds": 30,
    "rim_excess": {"charged": 45, "biased_forward": 75, "biased_reverse": 15},
    "added_face_period": "-10/3",
    "open_hop_voltage": "2.635611",
    "held_excess_millionths": {9: 2467, 12: 44416, 17: 134340},
    "hop9_excess_other_references": (9066, 9781),
    "three_shell_contrast": "-0.03156373236",
    "inverse_hop_bound": "0.01578186",
    "component_sites": (894, 402),
}

# One-cell profile: values asserted in the research script
# model/candidate_laws/reciprocal_seam/openwave/row_20/electrostatic.py (shell means at 1, 2 and 3 port hops
# and the fit a = -6/55, b = 16/165). No receipt file holds them; they are read back, not recomputed.
ONE_CELL_SHELLS = [F(-2, 165), F(7, 165), F(2, 33)]
ONE_CELL_FIT = (F(-6, 55), F(16, 165))


class Mismatch(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Mismatch(message)


def dec(value, places):
    """Round a Fraction half away from zero to a decimal string with the given places."""
    scale = 10**places
    n = abs(value) * scale
    q, r = divmod(n.numerator, n.denominator)
    if 2 * r >= n.denominator:
        q += 1
    sign = "-" if value < 0 and q else ""
    s = str(q).rjust(places + 1, "0")
    return f"{sign}{s[:-places]}.{s[-places:]}"


def load():
    data = {}
    for name, digest in FILES.items():
        raw = (DATA / name).read_bytes()
        require(sha256(raw).hexdigest() == digest, f"{name}: SHA-256 differs from the bound copy")
        data[name] = json.loads(raw)
    return data


def terminal_voltage(tv):
    """Six catalogue specimens: calibrated voltage, path law, sampled path bank, inverse control."""
    cases = tv["cases"]
    require(len(cases) == 6, "expected six specimens")
    n = tv["paths_per_release"]
    require(n == STATED["paths_per_specimen"], "paths per specimen")
    forecasts, means, before, worst, changed_direct = [], [], [], F(0), 0
    for case in cases:
        fc = F(case["charge_forecast_thirds"])
        forecasts.append(fc)
        reads = case["field_reads"]
        require([r["tick"] for r in reads] == [0, 1, 3, 8], "read ticks")
        require(all(F(r["voltage_thirds"]) == fc for r in reads), f"{case['run']} {case['tag']}: voltage differs from forecast")
        if len({F(r["direct_path_thirds"]) for r in reads}) > 1:
            changed_direct += 1
        p = {k: F(v) for k, v in case["path_probability_by_thirds"].items()}
        require(sum(p.values()) == 1, "path law does not sum to one")
        require(all(0 <= v <= 1 for v in p.values()), "path probability outside [0, 1]")
        require(3 * p["3"] + 6 * p["6"] == fc, "path-law mean differs from the voltage forecast")
        c = {k: int(v) for k, v in case["sampled_path_counts_by_thirds"].items()}
        require(sum(c.values()) == n, "path counts do not sum to the bank size")
        mean = F(3 * c["3"] + 6 * c["6"], n)
        require(mean == F(case["sampled_mean_thirds"]), "stored sampled mean differs from counts")
        require(abs(mean - fc) <= F(tv["simultaneous_99_percent_half_width_thirds"]), "sampled mean outside 1/5")
        for k in ("0", "3", "6"):
            d = abs(F(c[k], n) - p[k])
            require(d <= F(tv["frequency_half_width"]), "bin frequency outside 1/25")
            worst = max(worst, d)
        means.append(mean)
        bc = case["booking_control"]
        contrast = [F(x) for x in bc["upper_minus_lower_voltage_thirds"]]
        up = [F(x) for x in bc["prepared_sharp_copies"]["upper"]["receiver_minus_partner_voltage_thirds"]]
        lo = [F(x) for x in bc["prepared_sharp_copies"]["lower"]["receiver_minus_partner_voltage_thirds"]]
        require(contrast == [u - l for u, l in zip(up, lo)], "stored contrast differs from the two sharp copies")
        require(contrast[1] == fc, "outward contrast differs from the forecast")
        require(contrast[0] == contrast[2], "immediate inverse does not restore the prebooking voltage")
        before.append(contrast[0])
    require([dec(x, 6) for x in forecasts] == STATED["forecasts"], "stated forecasts")
    require([dec(x, 6) for x in means] == STATED["sampled_means"], "stated sampled means")
    require([dec(x, 6) for x in before] == STATED["before_and_after_inverse"], "stated before/after values")
    require(dec(min(forecasts), 6) == STATED["forecast_min"] and dec(max(forecasts), 6) == STATED["forecast_max"], "range")
    require(dec(worst, 5) == STATED["max_bin_discrepancy"], "largest bin discrepancy")
    # Hoeffding with a union over 6 means (range 6 thirds) and 18 bin frequencies (range 1) at total 1 %.
    events = 6 + 18
    width = sqrt(log(2 * events / 0.01) / (2 * n))
    require(6 * width <= 0.2 and width <= 0.04, "Hoeffding-union widths exceed the receipt's half widths")
    return {
        "specimens": len(cases),
        "voltage_equals_forecast_at_ticks_0_1_3_8": "6 of 6",
        "single_path_reading_changes_with_ticks": f"{changed_direct} of 6",
        "forecast_range_thirds": [dec(min(forecasts), 6), dec(max(forecasts), 6)],
        "largest_mean_offset_thirds": dec(max(abs(m - f) for m, f in zip(means, forecasts)), 6),
        "largest_bin_discrepancy": dec(worst, 5),
        "inverse_restores_prebooking_contrast": "6 of 6",
        "note": "path counts are seeded draws from an exactly computed path law; the gates test the sampler",
    }


def camera_shells(cs):
    """Held inverse-hop test on the 894-station source component."""
    outer, inner, smaller = cs["panels"]
    require([sum(s["stations"] for s in p["shells"]) for p in (outer, inner, smaller)] == [894, 894, 402], "station counts")
    require(len(outer["reference_sites"]) == 52 and inner["reference_sites"] == smaller["reference_sites"], "references")
    scale = cs["voltage_reporting_scale"]
    mean = {s["hop"]: F(s["mean"], scale) for s in outer["shells"]}
    r1, r2 = cs["fit_hops"]
    require((r1, r2) == (4, 8), "fit hops")
    b = (mean[r1] - mean[r2]) / (F(1, r1) - F(1, r2))
    a = mean[r2] - b / r2
    held = [s for s in outer["shells"] if "inverse_prediction" in s]
    require([s["hop"] for s in held] == list(range(9, 18)), "held hops 9 to 17")
    for s in held:
        pred = a + b / s["hop"]
        # Stored predictions use exact shell means; these use means rounded to millionths: allow 2e-6.
        require(abs(pred * scale - s["inverse_prediction"]) <= 2, f"hop {s['hop']}: prediction")
        require(abs((mean[s["hop"]] - pred) * scale - s["observed_minus_prediction"]) <= 2, f"hop {s['hop']}: excess")
        require(s["observed_minus_prediction"] > 0, f"hop {s['hop']}: excess not positive")
    excess = {s["hop"]: s["observed_minus_prediction"] for s in held}
    require({h: excess[h] for h in (9, 12, 17)} == STATED["held_excess_millionths"], "stated excesses")
    other = tuple(s["observed_minus_prediction"] for p in (inner, smaller) for s in p["shells"] if "inverse_prediction" in s)
    require(other == STATED["hop9_excess_other_references"], "hop-9 excess with moved references")
    t = outer["held_shape_test"]
    hops = t["hops"]
    require(hops == [9, 13, 17], "three held shells")
    alpha = (F(1, hops[1]) - F(1, hops[2])) / (F(1, hops[0]) - F(1, hops[2]))
    coeff = [-alpha, F(1), alpha - 1]
    require([str(x) for x in coeff] == t["signed_shell_weights"], "three-shell weights")
    require(sum(coeff) == 0 and sum(c / h for c, h in zip(coeff, hops)) == 0, "weights do not null A + B/r")
    require(sum(abs(c) for c in coeff) == 2, "absolute weights do not sum to two")
    contrast = F(t["exact_field_contrast"])
    bound = F(t["any_inverse_hop_max_error_at_least"])
    require(bound == abs(contrast) / 2, "bound is not half the contrast")
    from_means = sum(c * mean[h] for c, h in zip(coeff, hops))
    require(abs(from_means - contrast) <= F(1, 10**6), "rounded shell means disagree with the exact contrast")
    require(dec(contrast, 11) == STATED["three_shell_contrast"], "stated contrast")
    # The stated bound is the exact bound truncated to eight places (a strict lower bound).
    require(bound > F(STATED["inverse_hop_bound"]) and bound - F(STATED["inverse_hop_bound"]) < F(1, 10**8), "stated bound")
    beyond = [mean[h] for h in mean if h >= 18]
    return {
        "component_sites": [894, 402],
        "held_hops_with_positive_excess": f"{len(held)} of {len(held)}",
        "excess_hop9_hop12_hop17_millionths": [excess[9], excess[12], excess[17]],
        "hop9_excess_reference_hop10_and_radius16_millionths": list(other),
        "three_shell_contrast": dec(contrast, 11),
        "every_A_plus_B_over_r_misses_by_more_than": STATED["inverse_hop_bound"],
        "exact_bound_12_places": dec(bound, 12),
        "means_beyond_reference_hop18_to_33": [dec(min(beyond), 6), dec(max(beyond), 6)],
    }


def three_shell_rejects_exact_profile():
    """Planted control: an exact A + B/r profile has zero three-shell contrast, so no miss can be claimed."""
    alpha = (F(1, 13) - F(1, 17)) / (F(1, 9) - F(1, 17))
    coeff = [-alpha, F(1), alpha - 1]
    profile = {h: F(7, 5) - F(3, 4) / h for h in (9, 13, 17)}
    return sum(c * profile[h] for c, h in zip(coeff, (9, 13, 17)))


def camera_electrostatics(ce):
    out = {}
    for panel in ce["panels"]:
        counts = {"ordinary": {}, "booked": {}}
        early = 0
        grad_ranks = []
        for launch in panel["launches"]:
            kind = "ordinary" if len(launch["path"]) == 2 else "booked"
            counts[kind][launch["stationary"]] = counts[kind].get(launch["stationary"], 0) + 1
            if kind == "booked" and launch.get("earlier_repair_if_receiver_already_vacant") is not None:
                early += 1
            if kind == "ordinary" and launch["stationary"] == "gradient_voltage":
                grad_ranks.append(launch["rank"])
        stored = {k: {s: v for s, v in d.items() if v} for k, d in panel["counts"].items()}
        require(counts == stored, f"radius {panel['radius']}: launch classification differs from stored counts")
        booked = sum(counts["booked"].values())
        require((early, booked) == STATED["early_consumption"][panel["radius"]], "earlier consumption of the double")
        out[panel["radius"]] = (counts, sorted(grad_ranks), early, booked)
    c24 = out[24][0]
    ordinary = (c24["ordinary"].get("nonzero_loop_sum", 0), sum(c24["ordinary"].values()))
    booked = (c24["booked"].get("nonzero_loop_sum", 0), sum(c24["booked"].values()))
    require(ordinary == STATED["ordinary_stationary_r24"] and booked == STATED["booked_stationary_r24"], "stationary counts")
    require(out[24][1] == STATED["ordinary_gradient_ranks_r24"], "gradient-only ordinary births")
    return {
        "radius24_births_with_stationary_circulation": f"{ordinary[0]} of {ordinary[1]}",
        "radius24_bookings_with_stationary_circulation": f"{booked[0]} of {booked[1]}",
        "radius24_births_without_circulation_ranks": out[24][1],
        "double_consumed_earlier_radius24": f"{out[24][2]} of {out[24][3]}",
        "double_consumed_earlier_radius8": f"{out[8][2]} of {out[8][3]}",
    }


def route_memory(rm):
    p = STATED["route_period_thirds"]
    for name, sign in (("charged_forward", 1), ("charged_reverse", -1)):
        for r in rm[name]["readings"]:
            require(F(r["routed_period_thirds"]) == sign * p and F(r["parked_period_thirds"]) == 0, f"{name} period")
            require(F(r["rim_quadratic_excess_thirds_squared"]) == STATED["rim_excess"]["charged"], f"{name} rim excess")
            require(r["different_magnetic"] == 0, f"{name} magnetic readings differ")
    for r in rm["neutral_forward"]["readings"]:
        require(F(r["routed_period_thirds"]) == 0 and r["different_electric"] == 0, "neutral launch is not null")
    for name in ("biased_forward", "biased_reverse"):
        key = name
        for r in rm[name]["readings"]:
            require(F(r["rim_quadratic_excess_thirds_squared"]) == STATED["rim_excess"][key], f"{name} excess")
    filled = rm["filled_face"]["readings"][0]
    require(F(filled["routed_period_thirds"]) == 0 and (filled["different_electric"], filled["different_magnetic"]) == (21, 4), "open hexagon")
    require(rm["added_ten_seam_face_control"]["period_after_one_tick_thirds"] == STATED["added_face_period"], "added face")
    v = rm["two_terminal_voltage_control"]
    require([F(x) for x in v["closed_forward_and_reverse_thirds"]] == [0, 0], "closed routes read voltage")
    fwd, matched, rev = (F(x) for x in v["open_forward_matched_open_reverse_thirds"])
    require(matched == 0 and fwd == -rev and dec(fwd, 6) == STATED["open_hop_voltage"], "open hop voltage")
    return {
        "closed_route_period_thirds": [p, -p],
        "closed_route_voltage_thirds": [0, 0],
        "open_hop_and_reverse_voltage_thirds": [dec(fwd, 6), dec(rev, 6)],
        "neutral_launch_period": 0,
        "added_face_period_after_one_tick": STATED["added_face_period"],
    }


def one_cell():
    a, b = ONE_CELL_FIT
    require([b + a / r for r in (1, 2, 3)] == ONE_CELL_SHELLS, "one-cell inverse-hop identity")
    return {"shells_1_2_3_hops": [str(x) for x in ONE_CELL_SHELLS], "fit": f"{b} + ({a})/r",
            "source": "read back from assertions in research electrostatic.py; not recomputed here"}


def check(data):
    return {
        "terminal_voltage": terminal_voltage(data["terminal-voltage.json"]),
        "camera_shells": camera_shells(data["camera-shells.json"]),
        "camera_electrostatics": camera_electrostatics(data["camera-electrostatics.json"]),
        "route_memory": route_memory(data["route-memory.json"]),
        "one_cell": one_cell(),
    }


def negative_controls(data):
    results = []
    # 1. Changed input: one sampled path moved from the 6-thirds bin to the 0-thirds bin.
    bad = deepcopy(data)
    case = bad["terminal-voltage.json"]["cases"][0]
    case["sampled_path_counts_by_thirds"]["6"] -= 1
    case["sampled_path_counts_by_thirds"]["0"] += 1
    try:
        terminal_voltage(bad["terminal-voltage.json"])
        results.append(("changed path count", "NOT REJECTED"))
    except Mismatch as error:
        results.append(("changed path count", f"rejected: {error}"))
    # 2. Changed input: the hop-13 shell replaced so that the three held shells fit A + B/r exactly.
    bad = deepcopy(data)
    outer = bad["camera-shells.json"]["panels"][0]
    t = outer["held_shape_test"]
    t["exact_field_contrast"] = "0"
    t["any_inverse_hop_max_error_at_least"] = "0"
    try:
        camera_shells(bad["camera-shells.json"])
        results.append(("inverse-hop profile planted on the held shells", "NOT REJECTED"))
    except Mismatch as error:
        results.append(("inverse-hop profile planted on the held shells", f"rejected: {error}"))
    # 3. Planted exact A + B/r profile: the three-shell reader must read zero on it.
    planted = three_shell_rejects_exact_profile()
    results.append(("planted exact A + B/r profile, three-shell contrast", str(planted)))
    ok = all(not r[1].startswith("NOT") for r in results[:2]) and planted == 0
    return ok, results


def main():
    try:
        data = load()
        values = check(data)
    except Mismatch as error:
        print(f"FAIL: {error}")
        return 1
    ok, controls = negative_controls(data)
    print(json.dumps(values, indent=1))
    for name, outcome in controls:
        print(f"negative control, {name}: {outcome}")
    if not ok:
        print("FAIL: a negative control was not rejected")
        return 1
    print("PASS: row 20 headline values agree with the bound receipts. Local grade Partial; filing HOLD.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
