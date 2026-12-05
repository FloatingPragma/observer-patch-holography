"""Independent recomputation of the resonance on one cell, and the line lists on the release's booked exposures.

From the RER root, with NumPy, SciPy, SymPy and mpmath:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/cell_resonance/independent_check.py

Shares no code with resonance.py, second_method.mjs or prony_check.py and imports nothing from the RER code.
  * The wiring and the contrast weight are parsed as text from carrier.py and replay.py; the generator is written
    from the seam rule (I - S)/2 + kappa (n_a - n_b)^2 per open seam.
  * Exact port-zero levels and weights by Lagrange projectors (SymPy).
  * O's lines by ESPRIT on the even extension p(-n) = p(n) of the 33 click probabilities (mpmath, 50 digits).
  * B by a Pade matrix exponential in rung-major ordering, with a bisection on the slope for each centre; the rate
    ratio, the held-out lines, the choice of the anchor line, and a battery that runs 3 percent fast.
  * On both arms of the release's booked exposures (clocks/results.json): which lists of lines reproduce the click
    record of a port-zero load, with amplitudes of either sign and with nonnegative amplitudes, and the one-line
    fit of the two-mode clock record.
  * The two energy models of the registered work probe on the one-load words of one cell, written from their
    formulas, and the census of the lines that persist when two ports are disconnected.
Writes independent-check.json beside this file.
"""
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
import re

import numpy as np
import sympy as sp
from mpmath import mp, mpf, matrix as mpmatrix, cos as mcos, sin as msin, pi as mpi, svd_c, eig as meig, arg as marg, \
    sqrt as msqrt, fabs
from scipy.linalg import expm
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
INPUTS = ("model/executable_model/carrier.py", "model/experiments/joined_seam/replay.py",
          "model/candidate_laws/reciprocal_seam/clocks/results.json")
mp.dps = 50
KAPPA = int(re.search(r"^KAPPA = (\d+)$", (ROOT / INPUTS[1]).read_text(), re.M).group(1))
SEAMS = [tuple(map(int, pair)) for pair in re.findall(
    r"\((\d+), (\d+)\)", re.search(r"CELL_SEAMS = \(([\s\S]*?)\n\)", (ROOT / INPUTS[0]).read_text()).group(1))]
assert len(SEAMS) == 30 and KAPPA == 8
CLOCKS = json.loads((ROOT / INPUTS[2]).read_text())
ARMS = {arm["arm"]: [int(row[0]) for row in arm["bins"]] for arm in CLOCKS["native_terminal_spectroscopy"]["arms"]}
assert CLOCKS["native_terminal_spectroscopy"]["columns"][0] == "exposure_in_pi_over_six"
STRENGTH, EXPOSURE, RUNGS = 1 / 96, 48 * np.pi, 3
GRID = np.round(np.arange(40, 401) / 100, 2)


def holds_object(value):
    return isinstance(value, dict) or (isinstance(value, list) and any(holds_object(item) for item in value))


def compact(value, indent=0):
    """JSON text: one line for a list that holds no object, for a short object and for a row of plain values."""
    flat = json.dumps(value)
    plain = isinstance(value, dict) and not any(isinstance(item, (dict, list)) for item in value.values())
    if not holds_object(value) or len(flat) + indent <= (360 if plain else 118):
        return flat
    pad = " " * (indent + 1)
    if isinstance(value, dict):
        rows = [f"{pad}{json.dumps(key)}: {compact(item, indent + 1)}" for key, item in value.items()]
        return "{\n" + ",\n".join(rows) + "\n" + " " * indent + "}"
    return "[\n" + ",\n".join(pad + compact(item, indent + 1) for item in value) + "\n" + " " * indent + "]"


# ---------------------------------------------------------------- exact levels and weights at port zero

def adjacency(ports):
    index = {port: i for i, port in enumerate(ports)}
    matrix = sp.zeros(len(ports))
    for a, b in SEAMS:
        if a in index and b in index:
            matrix[index[a], index[b]] = matrix[index[b], index[a]] = 1
    return matrix, index


def port_zero_measure(removed=()):
    """Degrees, and the levels of the one-load generator with their weights at port zero (Lagrange projectors)."""
    ports = [port for port in range(12) if port not in removed]
    matrix, index = adjacency(ports)
    degrees = sp.diag(*[sum(matrix.row(i)) for i in range(len(ports))])
    generator = (degrees - matrix) / 2 + KAPPA * degrees
    levels = sorted({sp.nsimplify(level) for level in generator.eigenvals()}, key=float)
    measure = []
    for level in levels:
        projector = sp.eye(len(ports))
        for other in levels:
            if other != level:
                projector = projector * (generator - other * sp.eye(len(ports))) / (level - other)
        weight = sp.nsimplify(sp.simplify(projector[index[0], index[0]]))
        if weight != 0:
            measure.append((sp.simplify(level), weight))
    return sorted({int(degrees[i, i]) for i in range(len(ports))}), measure


def lines_of(measure):
    lines = {}
    for (low, w_low), (high, w_high) in combinations(measure, 2):
        gap = sp.nsimplify(sp.simplify(high - low))
        lines[gap] = lines.get(gap, 0) + 2 * w_low * w_high
    return sorted(lines.items(), key=lambda item: float(item[0]))


# ---------------------------------------------------------------- O: clicks and ESPRIT on the even extension

def clicks(measure, pulses):
    """Probability of a port-zero click of a port-zero load after each number of pulses of pi/6, at 50 digits."""
    levels = [mpf(sp.N(level - measure[0][0], 60)) for level, _ in measure]
    weights = [mpf(sp.N(weight, 60)) for _, weight in measure]
    return [sum(w * mcos(e * n * mpi / 6) for w, e in zip(weights, levels)) ** 2
            + sum(w * msin(e * n * mpi / 6) for w, e in zip(weights, levels)) ** 2 for n in pulses]


def esprit_even(record):
    """Lines of p(n) = constant + sum a_l cos(theta_l n) from its even extension; the rank counts the exponentials."""
    last = len(record) - 1
    sequence = [record[abs(n)] for n in range(-last, last + 1)]
    rows = last
    columns = len(sequence) - rows + 1
    hankel = mpmatrix(rows, columns)
    for i in range(rows):
        for j in range(columns):
            hankel[i, j] = sequence[i + j]
    left, singular, _ = svd_c(hankel)
    values = [singular[i] for i in range(min(rows, columns))]
    rank = sum(1 for value in values if value / values[0] > mpf(10) ** -30)
    upper, lower = mpmatrix(rows - 1, rank), mpmatrix(rows - 1, rank)
    for i in range(rows - 1):
        for j in range(rank):
            upper[i, j], lower[i, j] = left[i, j], left[i + 1, j]
    roots = meig((upper.H * upper) ** -1 * (upper.H * lower), left=False, right=False)
    lines = sorted({round(float(abs(marg(root)) * 6 / mp.pi), 12) for root in roots})
    return {"rank": rank, "singular_value_last_kept": float(values[rank - 1] / values[0]),
            "singular_value_first_dropped": float(values[rank] / values[0]),
            "lines": [line for line in lines if line > 1e-9]}


# ---------------------------------------------------------------- B: Pade exponential, rung-major ordering

def cell_matrix(removed=()):
    generator = np.zeros((12, 12))
    for a, b in SEAMS:
        if a in removed or b in removed:
            continue
        generator[a, a] += KAPPA + 0.5
        generator[b, b] += KAPPA + 0.5
        generator[a, b] -= 0.5
        generator[b, a] -= 0.5
    return generator


def gain(generator, g, rate=lambda g: g):
    joint = np.zeros((12 * RUNGS, 12 * RUNGS))
    for rung in range(RUNGS):
        joint[rung * 12:(rung + 1) * 12, rung * 12:(rung + 1) * 12] = generator + rate(g) * rung * np.eye(12)
    for rung in range(RUNGS - 1):                      # contact strength * P0 (x) (S + S^T)
        joint[rung * 12, (rung + 1) * 12] += STRENGTH
        joint[(rung + 1) * 12, rung * 12] += STRENGTH
    start = np.zeros(12 * RUNGS, complex)
    start[0] = 1
    final = expm(-1j * EXPOSURE * joint) @ start
    return 1 - float(np.sum(np.abs(final[:12]) ** 2))


def centre(generator, g0, **rate):
    low, high = g0 - 0.01, g0 + 0.01
    for _ in range(45):
        middle = (low + high) / 2
        if gain(generator, middle + 1e-7, **rate) > gain(generator, middle - 1e-7, **rate):
            low = middle
        else:
            high = middle
    return (low + high) / 2


def battery(generator, truth):
    """For every exact line: the scan point with the largest gain within two steps, and the refined centre."""
    scan = np.array([gain(generator, g) for g in GRID])
    rows = []
    for line in truth:
        near = int(np.argmin(np.abs(GRID - line)))
        best = max(range(max(0, near - 2), min(len(GRID), near + 3)), key=lambda k: scan[k])
        rows.append({"exact_line": line, "grid_line": float(GRID[best]), "refined_centre": centre(generator, line)})
    return rows


# ---------------------------------------------------------------- line lists on the release's booked exposures

def residual(lines, pulses, record):
    """Largest residual and amplitudes (constant first) of the best constant-plus-cosines model, at 50 digits."""
    design = mpmatrix([[mpf(1)] + [mcos(line * n * mpi / 6) for line in lines] for n in pulses])
    target = mpmatrix(record)
    amplitudes = (design.T * design) ** -1 * (design.T * target)
    miss = design * amplitudes - target
    return float(max(fabs(miss[i]) for i in range(len(pulses)))), [float(a) for a in amplitudes]


def release_exposures(measure):
    five = msqrt(5)
    golden, quarter = (five - 1) / 2, five - 2
    lists = {"lines_of_the_generator": [golden, (5 - five) / 2, (1 + five) / 2, five, mpf(3), (5 + five) / 2],
             "six_lines_b": [1 - golden, (1 + five) / 2, five, mpf(3), 5 - golden, 5 + golden],
             "six_lines_c": [golden, five, 2 + golden, mpf(3), 4 - golden, 6 - golden],
             "seven_lines": [golden, five, (7 - five) / 2, (3 + five) / 2, mpf(3), (7 + five) / 2, (13 - five) / 2]}
    levels = np.array([float(level - measure[0][0]) for level, _ in measure])
    weights = np.array([float(weight) for _, weight in measure])
    truth = sorted(float(gap) for gap, _ in lines_of(measure))
    g, q = float(golden), float(quarter)
    candidates = sorted([m + g for m in range(6)] + [m - g for m in range(1, 7)] + [m + q for m in range(6)]
                        + [m - q for m in range(1, 7)] + [float(m) for m in range(1, 6)])
    assert len(candidates) == 29 and all(0 < line < 6 for line in candidates)
    consecutive = clicks(measure, range(33))
    gap = (5 - np.sqrt(5)) / 2
    out = {"candidate_lines": {"rule": "every line in (0, 6) congruent to +-0.618, +-0.236 or 0 modulo 1",
                               "number": len(candidates), "lines": [round(line, 6) for line in candidates]},
           "declared_branch_of_the_registered_clock_fit": CLOCKS["native_terminal_spectroscopy"]["omega_branch"],
           "arms": {}}
    for arm, pulses in ARMS.items():
        record = clicks(measure, pulses)
        entry = {"pulses": pulses, "pulses_modulo_12": sorted({n % 12 for n in pulses}), "lists_at_50_digits": {}}
        for name, lines in lists.items():
            miss, amplitudes = residual(lines, pulses, record)
            entry["lists_at_50_digits"][name] = {
                "lines": [round(float(line), 6) for line in lines], "largest_residual": miss,
                "amplitudes_constant_first": [round(a, 6) for a in amplitudes],
                "smallest_amplitude": round(min(amplitudes[1:]), 6),
                "largest_residual_on_pulses_0_to_32": residual(lines, list(range(33)), consecutive)[0]}
        # every list of at most six candidate lines, in double precision
        t = np.array(pulses, float) * np.pi / 6
        y = np.abs(np.exp(-1j * np.outer(t, levels)) @ weights) ** 2
        cosines, one = np.column_stack([np.cos(line * t) for line in candidates]), np.ones((len(t), 1))
        exact, nonnegative, closest_other, tested = [], [], np.inf, 0
        for size in range(1, 7):
            for subset in combinations(range(len(candidates)), size):
                design = np.hstack([one, cosines[:, subset]])
                amplitudes, *_ = np.linalg.lstsq(design, y, rcond=None)
                miss = np.abs(design @ amplitudes - y).max()
                tested += 1
                if miss < 1e-10:
                    exact.append(([round(candidates[i], 6) for i in subset], float(miss)))
                    if (amplitudes >= -1e-10).all():
                        nonnegative.append([round(candidates[i], 6) for i in subset])
                else:
                    closest_other = min(closest_other, float(miss))
        entry["lists_of_at_most_six_candidate_lines"] = {
            "tested": tested, "exact_with_amplitudes_of_either_sign": [lines for lines, _ in exact],
            "largest_residual_of_an_exact_list": max(miss for _, miss in exact),
            "smallest_residual_of_any_other_list": closest_other,
            "exact_with_nonnegative_amplitudes": nonnegative}
        # with all 29 candidate lines allowed: the largest amplitude that each line can take in a nonnegative fit
        design = np.hstack([one, cosines])
        room = {}
        for k, line in enumerate(candidates):
            cost = np.zeros(design.shape[1])
            cost[k + 1] = -1
            found = linprog(cost, A_eq=design, b_eq=y, bounds=[(0, None)] * design.shape[1], method="highs")
            assert found.status == 0
            if -found.fun > 1e-9 and min(abs(line - exact_line) for exact_line in truth) > 1e-9:
                room[str(round(line, 6))] = round(float(-found.fun), 9)
        entry["nonnegative_fits_with_all_candidate_lines"] = {
            "lines_outside_the_list_of_the_generator_that_can_carry_amplitude": room,
            "largest_such_amplitude": max(room.values())}
        # the two-mode clock record of the registered click law: one line with free cosine, sine and constant
        n = np.array(pulses, float)
        cosine_arm = 1 / 6 + np.cos(gap * n * np.pi / 6) / (4 * np.sqrt(3))
        sine_arm = 1 / 6 + np.sin(gap * n * np.pi / 6) / (4 * np.sqrt(3))

        def one_line(line):
            design = np.column_stack([np.ones_like(n), np.cos(line * n * np.pi / 6), np.sin(line * n * np.pi / 6)])
            return max(np.abs(design @ np.linalg.lstsq(design, arm_record, rcond=None)[0] - arm_record).max()
                       for arm_record in (cosine_arm, sine_arm))

        scan = np.arange(0.005, 6.0, 0.0001)
        misses = np.array([one_line(line) for line in scan])
        minima = sorted((i for i in range(1, len(misses) - 1) if misses[i] <= misses[i - 1] and misses[i] <= misses[i + 1]),
                        key=lambda i: misses[i])[:4]
        entry["one_line_fit_of_the_two_mode_clock_record"] = {
            "residual_at_the_gap": float(one_line(gap)),
            "local_minima_on_a_scan_of_step_0p0001": [[round(float(scan[i]), 4), float(misses[i])] for i in minima]}
        out["arms"][arm] = entry
    # the same nonnegative question on the 33 consecutive pulses of the test
    t = np.arange(33) * np.pi / 6
    y = np.abs(np.exp(-1j * np.outer(t, levels)) @ weights) ** 2
    design = np.column_stack([np.ones_like(t)] + [np.cos(line * t) for line in candidates])
    largest = 0.0
    for k, line in enumerate(candidates):
        if min(abs(line - exact_line) for exact_line in truth) > 1e-9:
            cost = np.zeros(design.shape[1])
            cost[k + 1] = -1
            found = linprog(cost, A_eq=design, b_eq=y, bounds=[(0, None)] * design.shape[1], method="highs")
            assert found.status == 0
            largest = max(largest, round(float(-found.fun), 9))
    out["pulses_0_to_32"] = {"largest_amplitude_of_a_line_outside_the_list_of_the_generator_in_a_nonnegative_fit": largest}
    return out


# ---------------------------------------------------------------- the run

def run():
    out = {"release": {"clock_receipt": CLOCKS["release"],
                       "current_reciprocal_seam_release": "20261203-electric-seams-v1 (no run file is read: one cell, exact)"},
           "seed": "none: every reading is an exact probability", "digits": mp.dps,
           "inputs_sha256": {name: sha256((ROOT / name).read_bytes()).hexdigest() for name in INPUTS}}
    measures = {"complete_cell": port_zero_measure(), "ports_1_and_2_disconnected": port_zero_measure((1, 2))}
    whole, _ = adjacency(list(range(12)))
    hops = np.array(whole.tolist(), dtype=int)
    out["ports_1_and_2_graph_distance"] = 1 if hops[1, 2] else (2 if (hops @ hops)[1, 2] else 3)
    out["exact_cell"] = {name: {"open_seams_per_port": degrees,
                                "levels_and_port_zero_weights": [[str(level), str(weight)] for level, weight in measure],
                                "lines_and_click_amplitudes": [[str(gap), float(gap), str(amplitude)]
                                                               for gap, amplitude in lines_of(measure)]}
                         for name, (degrees, measure) in measures.items()}

    truth = {name: [float(gap) for gap, _ in lines_of(measure)] for name, (_, measure) in measures.items()}
    records = {name: clicks(measure, range(33)) for name, (_, measure) in measures.items()}
    out["O"] = {}
    for name, record in records.items():
        found = esprit_even(record)
        found["exponentials_expected"] = 1 + 2 * len(truth[name])
        found["largest_distance_to_an_exact_line"] = max(min(abs(a - b) for b in truth[name]) for a in found["lines"])
        out["O"][name] = found
    out["O"]["largest_change_of_a_click_probability_when_ports_1_and_2_are_disconnected"] = float(max(
        fabs(a - b) for a, b in zip(records["complete_cell"], records["ports_1_and_2_disconnected"])))

    generators = {"complete_cell": cell_matrix(), "ports_1_and_2_disconnected": cell_matrix((1, 2))}
    rows = {name: battery(generators[name], truth[name]) for name in generators}
    three = next(row for row in rows["complete_cell"] if abs(row["exact_line"] - 3) < 1e-9)
    ratio = three["refined_centre"] / 3.0
    out["B"] = {"ratio_fixed_on_the_line_at_3": ratio}
    for name, held in (("complete_cell", [row for row in rows["complete_cell"] if row is not three]),
                       ("ports_1_and_2_disconnected", rows["ports_1_and_2_disconnected"])):
        out["B"][name] = {
            "grid_lines": [row["grid_line"] for row in rows[name]],
            "refined_centres": [row["refined_centre"] for row in rows[name]],
            "largest_grid_deviation_from_ratio_times_line": max(abs(row["grid_line"] - ratio * row["exact_line"]) for row in held),
            "largest_refined_deviation_from_ratio_times_line": max(abs(row["refined_centre"] - ratio * row["exact_line"]) for row in held)}
    out["B"]["ratio_fixed_on_each_line_in_turn"] = [
        {"anchor_line": round(anchor["exact_line"], 6), "ratio": anchor["refined_centre"] / anchor["exact_line"],
         "largest_grid_deviation_of_the_other_five": max(
             abs(row["grid_line"] - anchor["refined_centre"] / anchor["exact_line"] * row["exact_line"])
             for row in rows["complete_cell"] if row is not anchor),
         "largest_refined_deviation_of_the_other_five": max(
             abs(row["refined_centre"] - anchor["refined_centre"] / anchor["exact_line"] * row["exact_line"])
             for row in rows["complete_cell"] if row is not anchor)} for anchor in rows["complete_cell"]]
    # a battery that runs 3 percent fast under the label g: the ratio takes up the scale, the held-out lines stay
    fast = [(line, centre(generators["complete_cell"], line / 1.03, rate=lambda g: 1.03 * g)) for line in truth["complete_cell"]]
    fast_ratio = next(c for line, c in fast if abs(line - 3) < 1e-9) / 3
    out["B"]["battery_three_percent_fast"] = {
        "rate_of_the_rung": "1.03 g", "ratio_fixed_on_the_line_at_3": fast_ratio,
        "largest_refined_deviation_from_ratio_times_line": max(abs(c - fast_ratio * line) for line, c in fast)}
    near = np.linspace(three["refined_centre"] - 0.05, three["refined_centre"] + 0.05, 201)
    profile = np.array([gain(generators["complete_cell"], g) for g in near])
    upper_half = near[profile >= profile.max() / 2]
    out["B"]["full_width_at_half_height_of_the_line_at_3"] = float(upper_half.max() - upper_half.min())

    out["release_exposures"] = release_exposures(measures["complete_cell"][1])

    # the two energy models of the registered work probe (work_probe.py: instrument) on the twelve one-load words
    words = [[int(port == a) for port in range(12)] for a in range(12)]
    out["work_probe_energy_models_on_the_one_load_words"] = {
        "site": sorted({sum((load - 1) ** 2 for load in word) for word in words}),
        "bond": sorted({sum({word[a], word[b]} == {0, 2} for a, b in SEAMS) for word in words})}

    # how many lines of the complete cell persist for every pair of disconnected ports (contrast term included)
    census = []
    for a, b in combinations(range(1, 12), 2):
        keep = [port for port in range(12) if port not in (a, b)]
        values, vectors = np.linalg.eigh(cell_matrix((a, b))[np.ix_(keep, keep)])
        weight = {}
        for value, w in zip(values, vectors[keep.index(0)] ** 2):
            weight[round(value, 7)] = weight.get(round(value, 7), 0) + w
        levels = [level for level, w in weight.items() if w > 1e-10]
        lines = {round(abs(x - y), 6) for x, y in combinations(levels, 2)}
        census.append(([a, b], sum(any(abs(line - exact) < 1e-5 for line in lines) for exact in truth["complete_cell"]),
                       float(max(lines))))
    out["disconnection_census"] = {
        "pairs_by_number_of_persisting_lines": {str(k): sum(1 for _, kept, _ in census if kept == k) for k in range(7)},
        "pairs_with_three_persisting_lines": [pair for pair, kept, _ in census if kept == 3],
        "largest_line_among_the_pairs_with_no_persisting_line": max(top for _, kept, top in census if kept == 0)}
    return out


if __name__ == "__main__":
    result = run()
    (HERE / "independent-check.json").write_text(compact(result) + "\n")
    print(compact({key: value for key, value in result.items() if key != "release_exposures"}))
    for arm, entry in result["release_exposures"]["arms"].items():
        print(arm, compact(entry["lists_of_at_most_six_candidate_lines"]))
