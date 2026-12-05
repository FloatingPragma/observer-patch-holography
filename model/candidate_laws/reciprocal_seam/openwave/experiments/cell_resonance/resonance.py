"""Resonance on one cell: owner clicks, battery rungs and the calibration of the rung (row 03, link 10).

From the RER root, with NumPy, SciPy and SymPy:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/cell_resonance/resonance.py

Owner O reads port-zero clicks at 33 exposures of its own hand and fits every line. Battery observer B holds a
commissioned three-rung battery of rung spacing g, coupled by a booked port-zero contact of fixed strength and
exposure, and reads the rungs gained while g is scanned. Weight observer W prices B's rung with the registered
weight, with the registered seam survey and with frame populations. The choices of the test are in choices.json.
Every reading is an exact probability. Writes resonance.json beside this file.
"""
from hashlib import sha256
from itertools import combinations
import json
from math import pi, sqrt
import os
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import least_squares, minimize_scalar
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
from model.executable_model.carrier import CELL_SEAMS  # noqa: E402
from model.experiments.joined_seam.replay import KAPPA  # noqa: E402
from model.candidate_laws.reciprocal_seam.clocks.audit import GAP, SWING, UNIT, pulse_probabilities  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.tag_phase import chamber  # noqa: E402
from model.candidate_laws.reciprocal_seam.thermal_probes.work.work_probe import (  # noqa: E402
    INITIAL_WEIGHT, MAX_WEIGHT, instrument, step, unload)

CHOICES = json.loads((HERE / "choices.json").read_text())
LAW = "model/candidate_laws/reciprocal_seam"
INPUTS = ["model/executable_model/carrier.py", "model/experiments/joined_seam/replay.py",
          f"{LAW}/openwave/row_02/energy_exchange/tag_phase.py", f"{LAW}/clocks/audit.py", f"{LAW}/clocks/results.json",
          f"{LAW}/thermal_probes/work/work_probe.py", f"{LAW}/openwave/row_02/transfer-weight.json",
          f"{LAW}/openwave/row_03/local_clock_fringe/attachments.py",
          f"{LAW}/openwave/row_03/local_clock_fringe/attachments.json", f"{LAW}/SPEC.md"]

PULSES = np.array(CHOICES["owner_O"]["exposures_in_pulses_of_pi_over_6"])
WITHDRAWN = np.array(CHOICES["owner_O"]["first_choice_withdrawn"]["exposures_in_pulses_of_pi_over_6"])
STRENGTH, EXPOSURE = 1 / 96, 48 * pi
GRID = np.round(np.arange(40, 401) / 100, 2)
FLOOR, WINDOW, VETO, VETO_FROM = 1e-3, 3, 1.5, 0.04
RUNGS = 3


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def receipt(relative):
    return json.loads((ROOT / LAW / relative).read_text())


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


# ---------------------------------------------------------------- the cell and O's record

def port_levels(generator, port=0):
    """Diagnostic of the computation: levels that carry weight at the port, and the weights."""
    values, vectors = np.linalg.eigh(generator)
    index = np.cumsum(np.r_[0, np.diff(values) > 1e-7])
    levels = np.bincount(index, weights=values) / np.bincount(index)
    weights = np.bincount(index, weights=vectors[port] ** 2)
    keep = weights > 1e-12
    return levels[keep], weights[keep]


def evolve(generator, exposure, state):
    values, vectors = np.linalg.eigh(generator)
    return vectors @ (np.exp(-1j * exposure * values) * (vectors.T @ state))


def click_record(generator, pulses, state, port=0):
    """Probability of O's port-zero click after each booked exposure of pulses * pi/6."""
    return np.array([abs(evolve(generator, n * UNIT, state)[port]) ** 2 for n in pulses])


def _cosines(omega, t, p):
    design = np.column_stack([np.ones_like(t)] + [np.cos(w * t) for w in omega])
    amplitude, *_ = np.linalg.lstsq(design, p, rcond=None)
    return design @ amplitude - p, amplitude


def fit_lines(pulses, p, tolerance=1e-11, most=14):
    """O's fit: constant plus K cosines of free frequency on (0, 6); K rises until the residual vanishes."""
    t = np.asarray(pulses, float) * UNIT
    scan = np.arange(0.05, 5.95 + 1e-9, 0.002)
    omega, trail = np.array([]), []
    for _ in range(most + 1):
        residual, amplitude = _cosines(omega, t, p)
        trail.append(float(np.sqrt(np.mean(residual ** 2))))
        if trail[-1] < tolerance or len(omega) == most:
            break
        added = min(scan, key=lambda w: np.linalg.norm(_cosines(np.r_[omega, w], t, p)[0]))
        solution = least_squares(lambda w: _cosines(w, t, p)[0], np.r_[omega, added], bounds=(0.02, 5.98),
                                 xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        omega = solution.x
    closed = trail[-1] < tolerance
    order = np.argsort(omega)
    jacobian = np.column_stack([np.ones_like(t)] + [np.cos(w * t) for w in omega]
                               + [-a * t * np.sin(w * t) for w, a in zip(omega, amplitude[1:])])
    # counting error that the same fit would carry with 2^24 starts per exposure (the number of the row record)
    model = np.clip(p, 1e-12, 1 - 1e-12)
    weighted = jacobian / np.sqrt(model * (1 - model) / 2 ** 24)[:, None]
    covariance = np.linalg.pinv(weighted.T @ weighted)
    errors = np.sqrt(np.diag(covariance))[len(omega) + 1:]
    return {"closed": bool(closed), "lines": omega[order].tolist(), "amplitudes": amplitude[1:][order].tolist(),
            "standard_error_of_each_line_at_16777216_starts_per_exposure": errors[order].tolist(),
            "constant": float(amplitude[0]), "residual_rms_by_number_of_lines": trail,
            "jacobian_rank": int(np.linalg.matrix_rank(jacobian)), "parameters": int(jacobian.shape[1]),
            "jacobian_condition": float(np.linalg.cond(jacobian))}


# ---------------------------------------------------------------- B's battery

def joint_generator(generator, g, strength, contact=None, rungs=RUNGS):
    """Cell plus battery: generator (x) 1 + g 1 (x) N + strength contact (x) (S + S^T).

    The contact defaults to the port-zero occupation projector, the effect that O's detector reads.
    """
    ports = len(generator)
    number = np.diag(np.arange(rungs, dtype=float))
    shift = np.diag(np.ones(rungs - 1), -1)
    if contact is None:
        contact = np.zeros((ports, ports))
        contact[0, 0] = 1
    return (np.kron(generator, np.eye(rungs)) + g * np.kron(np.eye(ports), number)
            + strength * np.kron(contact, shift + shift.T))


def rung_reading(generator, g, state, strength=STRENGTH, exposure=EXPOSURE, contact=None, rungs=RUNGS):
    """Probabilities of B's sharp rung reading after the booked contact; the battery starts on rung 0."""
    start = np.kron(state, np.eye(rungs)[0])
    final = evolve(joint_generator(generator, g, strength, contact, rungs), exposure, start)
    return (abs(final) ** 2).reshape(len(generator), rungs).sum(axis=0)


def registered_rails():
    """The same battery mechanism on the commissioned rails of the row record (attachments.py, vacuum_work_control).

    There the stock leaves a rail of energy 8 or 9 for a parked store of energy 0 while a two-rung battery rises.
    The registered expression for a hit is (coupling / rabi * sin(rabi * dwell))^2.
    """
    record = receipt("openwave/row_03/local_clock_fringe/attachments.json")
    scan, shots = record["rail_to_parked_store_work"], record["shots_per_setting"]
    coupling, dwell = scan["coupling"], scan["dwell_in_booked_exposure"]
    exchange = np.array([[0.0, 1.0], [1.0, 0.0]])
    worst, rows = 0.0, []
    for mode, rail in (("even", KAPPA), ("odd", KAPPA + 1)):
        for entry in scan["mode_and_battery_records"][mode]["gap_scan"]:
            gap = entry["battery_gap"]
            hit = rung_reading(np.diag([float(rail), 0.0]), gap, np.array([1.0, 0.0]), strength=coupling,
                               exposure=dwell, contact=exchange, rungs=2)[1]
            rabi = sqrt(coupling ** 2 + ((rail - gap) / 2) ** 2)
            worst = max(worst, abs(hit - (coupling / rabi * np.sin(rabi * dwell)) ** 2))
            rows.append({"rail": mode, "battery_gap": gap, "expected_hits": float(hit * shots),
                         "hits_in_the_receipt": entry["store_and_battery_up"]})
    return {"coupling": coupling, "dwell": dwell, "starts": shots,
            "largest_difference_from_the_registered_expression": float(worst),
            "largest_expected_hits_off_resonance": max(r["expected_hits"] for r in rows if r["hits_in_the_receipt"] < shots),
            "largest_hits_off_resonance_in_the_receipt": max(r["hits_in_the_receipt"] for r in rows if r["hits_in_the_receipt"] < shots),
            "expected_hits_on_resonance": [r["expected_hits"] for r in rows if r["hits_in_the_receipt"] == shots]}


def battery_scan(generator, state, grid=GRID, **contact):
    return np.array([rung_reading(generator, g, state, **contact) for g in grid])


def find_lines(grid, gain, exposure=EXPOSURE):
    """Declared line rule of choices.json on the scan."""
    peaks = [i for i in range(len(grid))
             if gain[i] >= FLOOR and gain[i] == gain[max(0, i - WINDOW):i + WINDOW + 1].max()]
    kept = []
    for i in peaks:
        lobe = any(gain[j] > gain[i] and abs(grid[i] - grid[j]) >= VETO_FROM
                   and gain[i] <= VETO * gain[j] * (2 / (abs(grid[i] - grid[j]) * exposure)) ** 2 for j in peaks)
        if not lobe:
            kept.append(i)
    return kept, [i for i in peaks if i not in kept]


def refine(generator, g0, state, **contact):
    found = minimize_scalar(lambda g: rung_reading(generator, g, state, **contact)[0],
                            bounds=(g0 - 0.01, g0 + 0.01), method="bounded", options={"xatol": 1e-12})
    return float(found.x), float(1 - found.fun)


def first_order(generator, g, state, strength=STRENGTH, exposure=EXPOSURE):
    """Closed form of the gain to second order in the strength (a check of the propagation)."""
    values, vectors = np.linalg.eigh(generator)
    amplitude = vectors.T @ state
    detuning = values[:, None] + g - values[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        kernel = np.where(abs(detuning) < 1e-12, exposure, (np.exp(1j * detuning * exposure) - 1) / (1j * detuning))
    transfer = (vectors[0][:, None] * vectors[0][None, :]) * kernel
    return float(strength ** 2 * np.sum(abs(transfer @ amplitude) ** 2))


def read_battery(generator, state, **contact):
    """B's scan, the probability of a gain, the lines of the declared rule and the vetoed maxima."""
    scan = battery_scan(generator, state, **contact)
    gain = 1 - scan[:, 0]
    lines = []
    kept, vetoed = find_lines(GRID, gain, contact.get("exposure", EXPOSURE))
    for i in kept:
        centre, height = refine(generator, GRID[i], state, **contact)
        lines.append({"grid_line": float(GRID[i]), "grid_gain": float(gain[i]), "refined_centre": centre,
                      "refined_gain": height, "two_rungs_at_grid_line": float(scan[i, 2])})
    return scan, gain, lines, [{"grid_point": float(GRID[i]), "gain": float(gain[i])} for i in vetoed]


def level_parts(generator, state):
    """The parts of a start state on the levels of the cell: the mixture that an unread hand exposure leaves."""
    values, vectors = np.linalg.eigh(generator)
    index = np.cumsum(np.r_[0, np.diff(values) > 1e-7])
    parts = []
    for k in range(index.max() + 1):
        block = vectors[:, index == k]
        part = block @ (block.T @ state)
        if part @ part > 1e-12:
            parts.append((float(part @ part), part / np.sqrt(part @ part)))
    return parts


def phase_averaged(generator, state, lines):
    """B's reading for a load held for an unread hand exposure before the contact (average over the start phase)."""
    parts = level_parts(generator, state)

    def gain(g):
        return sum(w * (1 - rung_reading(generator, g, part)[0]) for w, part in parts)

    rows = []
    for row in lines:
        found = minimize_scalar(lambda g: -gain(g), bounds=(row["grid_line"] - 0.01, row["grid_line"] + 0.01),
                                method="bounded", options={"xatol": 1e-12})
        steps = [round(row["grid_line"] + k / 100, 2) for k in (-1, 0, 1)]
        rows.append({"grid_line": max(steps, key=gain), "refined_centre": float(found.x), "refined_gain": float(-found.fun),
                     "centre_minus_exact": float(found.x) - row["nearest_exact_level_difference"]})
    # the same average taken over 400 start exposures, at the first line
    joint = joint_generator(generator, rows[0]["refined_centre"], STRENGTH)
    values, vectors = np.linalg.eigh(joint)
    total = 0.0
    for k in range(400):
        start = np.kron(evolve(generator, 0.37 + 1.7 * k, state.astype(complex)), np.eye(RUNGS)[0])
        final = vectors @ (np.exp(-1j * EXPOSURE * values) * (vectors.T @ start))
        total += 1 - (abs(final) ** 2).reshape(len(generator), RUNGS).sum(axis=0)[0]
    return {"lines": rows, "largest_centre_deviation": max(abs(r["centre_minus_exact"]) for r in rows),
            "check_average_over_400_start_exposures_at_first_line": total / 400}


# ---------------------------------------------------------------- comparison of O and B

def compare(owner_lines, battery_lines, ratio):
    """B's lines against the ratio times O's lines: equal number, one to one, and the largest deviations."""
    predicted = [ratio * w for w in owner_lines]
    rows, matched = [], len(predicted) == len(battery_lines)
    for row in battery_lines:
        nearest = min(predicted, key=lambda x: abs(x - row["grid_line"]))
        rows.append({"B_grid_line": row["grid_line"], "B_refined_centre": row["refined_centre"],
                     "ratio_times_O_line": nearest, "grid_minus_prediction": row["grid_line"] - nearest,
                     "refined_minus_prediction": row["refined_centre"] - nearest})
    used = {r["ratio_times_O_line"] for r in rows}
    return {"lines_of_O": len(predicted), "lines_of_B": len(battery_lines),
            "one_to_one": matched and len(used) == len(predicted),
            "largest_grid_deviation": max(abs(r["grid_minus_prediction"]) for r in rows),
            "largest_refined_deviation": max(abs(r["refined_minus_prediction"]) for r in rows), "rows": rows}


def relabelled_battery(generator, state, owner_lines, owner_three, rate):
    """The comparison for a battery whose rate on the booked exposure is rate(g) under the rung label g."""
    def reading(g):
        return rung_reading(generator, rate(g), state)

    gain = 1 - np.array([reading(g) for g in GRID])[:, 0]
    lines = []
    for i in find_lines(GRID, gain)[0]:
        found = minimize_scalar(lambda g: reading(g)[0], bounds=(GRID[i] - 0.01, GRID[i] + 0.01),
                                method="bounded", options={"xatol": 1e-12})
        lines.append({"grid_line": float(GRID[i]), "refined_centre": float(found.x)})
    three = max(lines, key=lambda r: r["grid_line"] if r["grid_line"] < 3.1 else 0)
    ratio = three["refined_centre"] / owner_three
    held = compare([w for w in owner_lines if w != owner_three], [r for r in lines if r is not three], ratio)
    return {"B_grid_lines": [r["grid_line"] for r in lines], "ratio_fixed_on_the_line_of_O_at_3": ratio,
            "held_out_largest_grid_deviation": held["largest_grid_deviation"],
            "held_out_largest_refined_deviation": held["largest_refined_deviation"],
            "criterion_grid_one_scan_step": bool(held["one_to_one"] and held["largest_grid_deviation"] <= 0.01 + 1e-12),
            "criterion_refined_half_step": bool(held["largest_refined_deviation"] <= 0.005),
            "refined_centre_over_O_line_on_the_held_out_lines": [
                r["B_refined_centre"] / (r["ratio_times_O_line"] / ratio) for r in held["rows"]]}


# ---------------------------------------------------------------- W's registered weight

def registered_models_on_one_load():
    """The two registered energy models of the work probe on the twelve one-load words of one cell.

    The registered instrument receives the 30 seams of the cell as the contacts of its twelve stations.
    """
    peers = {a: sorted({x + y - a for x, y in CELL_SEAMS if a in (x, y)}) for a in range(12)}
    energy = instrument(lambda owner: (0, 0, [(rank + 1, peer, 0, 0, 0) for rank, peer in enumerate(peers[owner])]),
                        list(range(12)))
    words = [tuple(int(port == a) for port in range(12)) for a in range(12)]
    return {model: {"energy_of_the_twelve_one_load_words": sorted({int(energy(word, model)) for word in words}),
                    "weight_gain_of_the_registered_stroke_half_units": sorted(
                        {step(word, INITIAL_WEIGHT, "swap", energy, model)[1] - INITIAL_WEIGHT for word in words})}
            for model in ("site", "bond")}


def price_rung(half_units):
    """One battery rung priced by the registered stroke; the price is a declared number of weight half-units."""
    def ledger(reading, _model):
        return half_units * reading[0]

    reading = (1, 0)                      # the rung is occupied; the stroke empties it
    if float(half_units) != int(half_units):
        return {"declared_half_units": float(half_units), "stroke": "refused: no rung of the ladder at that height"}
    half_units = int(half_units)
    after, weight = step(reading, INITIAL_WEIGHT, "swap", ledger, "declared")
    back = step(after, weight, "swap", ledger, "declared")
    rest, click = unload(weight, 0, INITIAL_WEIGHT)
    return {"declared_half_units": int(half_units), "stroke": "completed" if after == (0, 1) else "refused: capacity",
            "weight_gain_half_units": weight - INITIAL_WEIGHT, "second_load_click": click,
            "weight_after_unloading": rest, "reverse_stroke_restores": back == (reading, INITIAL_WEIGHT),
            "ledger_balances": ledger(after, None) + weight == ledger(reading, None) + INITIAL_WEIGHT}


def weight_ledger(lines_by_cell):
    tables = {"linear_2_half_units_per_unit_g": lambda g: 2 * g, "linear_1_half_unit_per_unit_g": lambda g: g,
              "planted_nonlinear_table": lambda g: {0.5: 2, 2.0: 3, 2.5: 4, 3.0: 6}.get(g, 2 * g)}
    report = {}
    for name, price in tables.items():
        rows = []
        for cell, lines in lines_by_cell.items():
            for exact, value in lines:
                declared = sp.nsimplify(price(float(value))) if exact.is_rational else None
                if declared is None:
                    rows.append({"cell": cell, "line": str(exact), "stroke": "refused: irrational price"})
                    continue
                entry = {"cell": cell, "line": str(exact), **price_rung(float(declared))}
                if entry["stroke"] == "completed":
                    entry["half_units_per_unit_of_O_line"] = entry["weight_gain_half_units"] / float(value)
                rows.append(entry)
        done = [r for r in rows if r.get("stroke") == "completed"]
        refusals = sorted({r["stroke"] for r in rows} - {"completed"})
        constants = sorted({round(r["half_units_per_unit_of_O_line"], 12) for r in done})
        report[name] = {"priced_lines": len(done), "refused_lines": len(rows) - len(done),
                        "refusals": {reason: sum(r["stroke"] == reason for r in rows) for reason in refusals},
                        "every_instrument_check_passes": all(r["reverse_stroke_restores"] and r["ledger_balances"]
                                                             for r in done),
                        "constants_read": constants, "one_constant": len(constants) == 1,
                        "priced": [{key: r[key] for key in ("cell", "line", "declared_half_units", "weight_gain_half_units",
                                                            "second_load_click", "half_units_per_unit_of_O_line")}
                                   for r in done]}
    return report


# ---------------------------------------------------------------- exact parts (SymPy)

def exact_cell(seams, removed=()):
    """Exact port-zero levels and weights of (D - A)/2 on the open seams; the contrast term is added apart."""
    ports = [p for p in range(12) if p not in removed]
    position = {p: i for i, p in enumerate(ports)}
    half_laplacian = sp.zeros(len(ports))
    degree = dict.fromkeys(ports, 0)
    for a, b in seams:
        if a in removed or b in removed:
            continue
        degree[a] += 1
        degree[b] += 1
        for x, y in ((a, a), (b, b)):
            half_laplacian[position[x], position[y]] += sp.Rational(1, 2)
        half_laplacian[position[a], position[b]] -= sp.Rational(1, 2)
        half_laplacian[position[b], position[a]] -= sp.Rational(1, 2)
    assert len(set(degree.values())) == 1, "the contrast term is not a common energy on this cell"
    x = sp.symbols("x")
    start = sp.zeros(len(ports), 1)
    start[position[0]] = 1
    krylov = [start]
    while sp.Matrix.hstack(*krylov, half_laplacian * krylov[-1]).rank() > len(krylov):
        krylov.append(half_laplacian * krylov[-1])
    basis = sp.Matrix.hstack(*krylov)
    relation = (basis.T * basis).LUsolve(basis.T * (half_laplacian * krylov[-1]))
    minimal = sp.Poly(x ** len(krylov) - sum(relation[i] * x ** i for i in range(len(krylov))), x)
    levels = sorted(sp.roots(minimal, x), key=lambda r: float(r))
    assert len(levels) == len(krylov)
    weights = []
    for level in levels:
        vector = start
        for other in levels:
            if other != level:
                vector = (half_laplacian - other * sp.eye(len(ports))) * vector / (level - other)
        weights.append(sp.nsimplify(sp.simplify(vector[position[0]])))
    assert sp.simplify(sum(weights) - 1) == 0
    common = (KAPPA) * next(iter(degree.values()))
    lines = {}
    for (lo, wl), (hi, wh) in combinations(zip(levels, weights), 2):
        gap = sp.simplify(hi - lo)
        entry = lines.setdefault(gap, {"click_amplitude": 0, "gain_weight": 0})
        entry["click_amplitude"] += 2 * wl * wh
        entry["gain_weight"] += wh ** 2 * wl
    return {"open_seams_per_port": next(iter(degree.values())), "common_contrast_energy_per_load": common,
            "levels": levels, "weights": weights,
            "lines": sorted(((g, v) for g, v in lines.items()), key=lambda item: float(item[0]))}


def population_reading(levels, weights):
    """W as reader of mode populations (the record named by CLOCKS.md): log ratio over line, per line."""
    gibbs = [sp.exp(-sp.Rational(1, 2) * e) for e in levels]
    references = {"stationary_populations_of_the_port_zero_load": weights,
                  "planted_gibbs_reference_beta_one_half": [g / sum(gibbs) for g in gibbs]}
    report = {}
    for name, population in references.items():
        rows = []
        for (lo, plo), (hi, phi) in combinations(zip(levels, population), 2):
            constant = sp.log(plo / phi) / (hi - lo)
            rows.append({"line": str(sp.simplify(hi - lo)), "log_ratio_over_line": float(constant),
                         "exact": str(sp.simplify(constant))})
        values = [r["log_ratio_over_line"] for r in rows]
        report[name] = {"populations": [str(sp.nsimplify(sp.simplify(q))) for q in population] if name[0] == "s"
                        else [float(q) for q in population],
                        "rows": rows, "smallest": min(values), "largest": max(values),
                        "one_constant": max(values) - min(values) < 1e-12}
    return report


# ---------------------------------------------------------------- the run

def run():
    clock_receipt, weight_receipt = receipt("clocks/results.json"), receipt("openwave/row_02/transfer-weight.json")
    out = {"release": {"clock_receipt": clock_receipt["release"],
                       "current_reciprocal_seam_release": "20261203-electric-seams-v1 (no run file is read: one cell, exact)",
                       "weight_step_receipt": weight_receipt["release"]},
           "seed": "none: every reading is an exact probability",
           "inputs_sha256": {**{name: digest(ROOT / name) for name in INPUTS}, "choices.json": digest(HERE / "choices.json")},
           "choices": "choices.json", "units": "booked exposure in native units; one pulse is pi/6"}

    # the registered generator and the registered clock
    generator = chamber(CELL_SEAMS)
    adjacency = np.zeros((12, 12))
    for a, b in CELL_SEAMS:
        adjacency[a, b] = adjacency[b, a] = 1
    assert np.array_equal(generator, 5 * KAPPA * np.eye(12) + (5 * np.eye(12) - adjacency) / 2)
    uniform = np.full(12, 1 / sqrt(12))
    values, vectors = np.linalg.eigh(generator)
    band = vectors[:, np.isclose(values, 5 * KAPPA + GAP)]
    bright = 2 * (band @ band[0])
    load = np.eye(12)[0]
    both = np.r_[PULSES, WITHDRAWN]
    hand = np.array([click_record(generator, both, (uniform + bright) / sqrt(2)),
                     click_record(generator, both, (uniform + 1j * bright) / sqrt(2))]).T
    out["registered_clock"] = {
        "largest_difference_from_pulse_probabilities": float(abs(hand - pulse_probabilities(both, GAP)).max()),
        "exposures_checked": int(len(both)), "swing": SWING, "gap": GAP}
    assert out["registered_clock"]["largest_difference_from_pulse_probabilities"] < 1e-12

    out["battery_mechanism_on_the_registered_rails"] = registered_rails()
    assert out["battery_mechanism_on_the_registered_rails"]["largest_difference_from_the_registered_expression"] < 1e-10

    exact = {"complete_cell": exact_cell(CELL_SEAMS), "ports_1_and_2_disconnected": exact_cell(CELL_SEAMS, (1, 2))}
    out["exact_cell"] = {name: {"open_seams_per_port": cell["open_seams_per_port"],
                                "common_contrast_energy_per_load": cell["common_contrast_energy_per_load"],
                                "levels_above_the_common_energy": [str(v) for v in cell["levels"]],
                                "port_zero_weights": [str(v) for v in cell["weights"]],
                                "lines": [{"line": str(g), "value": float(g), "O_click_amplitude": str(v["click_amplitude"]),
                                           "B_gain_weight": str(v["gain_weight"])} for g, v in cell["lines"]]}
                         for name, cell in exact.items()}
    # a ratio in Q(sqrt 5) is rational exactly when it equals its conjugate under sqrt 5 -> -sqrt 5
    ratios = [sp.radsimp(a / b) for (a, _), (b, _) in combinations(exact["complete_cell"]["lines"], 2)]
    conjugate_differs = [sp.simplify(r - r.subs(sp.sqrt(5), -sp.sqrt(5))) != 0 for r in ratios]
    out["exact_cell"]["complete_cell"]["pairwise_line_ratios"] = [str(r) for r in ratios]
    out["exact_cell"]["complete_cell"]["pairwise_line_ratios_irrational"] = [bool(x) for x in conjugate_differs]
    assert all(conjugate_differs) and len(ratios) == 15

    cells = {"complete_cell": generator,
             "ports_1_and_2_disconnected": chamber([s for s in CELL_SEAMS if 1 not in s and 2 not in s])}
    for name, matrix in cells.items():
        levels, weights = port_levels(matrix)
        cell = exact[name]
        assert np.allclose(levels, [cell["common_contrast_energy_per_load"] + float(v) for v in cell["levels"]])
        assert np.allclose(weights, [float(v) for v in cell["weights"]])

    # diagnostic behind the choice of ports 1 and 2: port-zero levels and largest line for every pair of removed ports
    census = {}
    for a, b in combinations(range(1, 12), 2):
        open_seams = [seam for seam in CELL_SEAMS if a not in seam and b not in seam]
        degrees = {q: sum(q in seam for seam in open_seams) for q in range(12) if q not in (a, b)}
        levels, weights = port_levels(chamber(open_seams))
        key = (len(levels), len(set(degrees.values())) == 1)
        entry = census.setdefault(key, {"port_zero_levels": len(levels), "contrast_term_common": key[1], "pairs": [],
                                        "largest_line": 0.0, "largest_click_amplitude_of_a_line_above_6": 0.0})
        entry["pairs"].append([a, b])
        entry["largest_line"] = max(entry["largest_line"], float(levels.max() - levels.min()))
        above = [2 * weights[i] * weights[j] for i in range(len(levels)) for j in range(i)
                 if abs(levels[i] - levels[j]) > 6]
        entry["largest_click_amplitude_of_a_line_above_6"] = max([entry["largest_click_amplitude_of_a_line_above_6"], *above])
    out["disconnection_census"] = sorted(census.values(), key=lambda e: (e["port_zero_levels"], not e["contrast_term_common"]))

    # O and B on both cells
    readings, scans = {}, {}
    for name, matrix in cells.items():
        clicks = click_record(matrix, PULSES, load)
        owner = fit_lines(PULSES, clicks)
        assert owner["closed"], "O's fit did not close"
        scans[name], gain, lines, vetoed = read_battery(matrix, load)
        truth = [float(g) for g, _ in exact[name]["lines"]]
        owner["largest_distance_to_an_exact_level_difference"] = float(max(
            min(abs(w - t) for t in truth) for w in owner["lines"]))
        for row in lines:
            row["first_order_gain_at_centre"] = first_order(matrix, row["refined_centre"], load)
            row["nearest_exact_level_difference"] = min(truth, key=lambda t: abs(t - row["refined_centre"]))
            row["centre_minus_exact"] = row["refined_centre"] - row["nearest_exact_level_difference"]
        away = np.array([min(abs(g - t) for t in truth) for g in GRID]) >= 0.20
        readings[name] = {"O": {"pulses": PULSES.tolist(), "click_probability": clicks.tolist(), **owner},
                          "B": {"scan": "rung spacing g from 0.40 to 4.00 in steps of 0.01, 361 points",
                                "probability_of_a_gain_at_each_scan_point": gain.tolist(), "lines": lines,
                                "maxima_vetoed_as_side_lobes": vetoed,
                                "largest_gain_0p20_or_more_from_every_line": float(gain[away].max()),
                                "scan_points_0p20_or_more_from_every_line": int(away.sum()),
                                "smallest_line_gain": min(r["grid_gain"] for r in lines),
                                "largest_two_rung_probability": float(scans[name][:, 2].max())}}
    out["readings"] = readings

    # diagnostic of the withdrawn exposures: O's fit of free sign on the release's 33 outbound exposures
    withdrawn = {}
    for name, matrix in cells.items():
        record = click_record(matrix, WITHDRAWN, load)
        other = fit_lines(WITHDRAWN, record)
        primary = readings[name]["O"]
        t = WITHDRAWN * UNIT
        model = primary["constant"] + sum(a * np.cos(w * t) for w, a in zip(primary["lines"], primary["amplitudes"]))
        withdrawn[name] = {"pulses_modulo_12": sorted({int(n) % 12 for n in WITHDRAWN}),
                           "fit_closed": other["closed"], "lines_of_the_fit": other["lines"],
                           "amplitudes_of_the_fit": other["amplitudes"],
                           "residual_rms_of_the_fit": other["residual_rms_by_number_of_lines"][-1],
                           "residual_rms_of_the_primary_line_list_on_these_exposures": float(np.sqrt(np.mean((model - record) ** 2))),
                           "lines_of_the_fit_absent_from_the_primary_list": [
                               w for w in other["lines"] if min(abs(w - q) for q in primary["lines"]) > 1e-6]}
    out["withdrawn_release_exposures"] = {"pulses": WITHDRAWN.tolist(), "cells": withdrawn}

    # the ratio: fixed on the line at 3 of the complete cell, five held out, then carried to the altered cell
    owner_lines = readings["complete_cell"]["O"]["lines"]
    battery_lines = readings["complete_cell"]["B"]["lines"]
    owner_three = min(owner_lines, key=lambda w: abs(w - 3))
    battery_three = min(battery_lines, key=lambda r: abs(r["grid_line"] - 3))
    ratio = {"from_grid_line": battery_three["grid_line"] / owner_three,
             "from_refined_centre": battery_three["refined_centre"] / owner_three,
             "O_line": owner_three, "B_grid_line": battery_three["grid_line"],
             "B_refined_centre": battery_three["refined_centre"]}
    held = compare([w for w in owner_lines if w != owner_three],
                   [r for r in battery_lines if r is not battery_three], ratio["from_refined_centre"])
    altered = compare(readings["ports_1_and_2_disconnected"]["O"]["lines"],
                      readings["ports_1_and_2_disconnected"]["B"]["lines"], ratio["from_refined_centre"])
    unaltered_guess = compare(owner_lines, readings["ports_1_and_2_disconnected"]["B"]["lines"], ratio["from_refined_centre"])
    out["rate_ratio"] = {"meaning": "B's rung spacing at a line over O's click line, both rates on one booked exposure",
                         "fixed_on_the_line_at_3": ratio, "held_out_five_lines": held,
                         "criterion_grid_one_scan_step": bool(held["one_to_one"] and held["largest_grid_deviation"] <= 0.01 + 1e-12),
                         "criterion_refined_half_step": bool(held["largest_refined_deviation"] <= 0.005),
                         "refined_centre_over_O_line_on_all_six_lines": [
                             r["refined_centre"] / min(owner_lines, key=lambda w: abs(w - r["refined_centre"]))
                             for r in battery_lines]}
    out["control_two_ports_disconnected"] = {
        "ports": [1, 2], "carried_ratio": ratio["from_refined_centre"], "B_against_ratio_times_O_altered": altered,
        "passes": bool(altered["one_to_one"] and altered["largest_grid_deviation"] <= 0.01 + 1e-12),
        "B_altered_against_ratio_times_O_complete": {k: unaltered_guess[k] for k in
                                                     ("lines_of_O", "lines_of_B", "one_to_one", "largest_grid_deviation")},
        "largest_change_of_an_O_click_probability": float(abs(
            np.array(readings["complete_cell"]["O"]["click_probability"])
            - np.array(readings["ports_1_and_2_disconnected"]["O"]["click_probability"])).max()),
        "complete_cell_lines_absent_from_B_altered": [
            r["grid_line"] for r in battery_lines
            if all(abs(r["grid_line"] - q["grid_line"]) > 0.01 + 1e-12 for q in readings["ports_1_and_2_disconnected"]["B"]["lines"])],
        "complete_cell_lines_present_in_B_altered": [
            r["grid_line"] for r in battery_lines
            if any(abs(r["grid_line"] - q["grid_line"]) <= 0.01 + 1e-12 for q in readings["ports_1_and_2_disconnected"]["B"]["lines"])]}

    # line strengths: B's gains against O's fitted amplitudes (first order: gain = (strength exposure)^2 w_hi^2 w_lo)
    strengths = []
    for row in battery_lines:
        gap, entry = min(exact["complete_cell"]["lines"], key=lambda item: abs(float(item[0]) - row["refined_centre"]))
        strengths.append({"line": str(gap), "B_refined_gain": row["refined_gain"],
                          "first_order_from_weights": float((STRENGTH * EXPOSURE) ** 2 * entry["gain_weight"]),
                          "ratio": row["refined_gain"] / float((STRENGTH * EXPOSURE) ** 2 * entry["gain_weight"])})
    into_uniform = [r for r in battery_lines if any(abs(r["grid_line"] - x) < 0.011 for x in (1.38, 3.0, 3.62))]
    out["line_strengths"] = {"rows": strengths,
                             "uniform_level_lines_square_root_gain_ratios": [
                                 sqrt(r["refined_gain"] / into_uniform[0]["refined_gain"]) for r in into_uniform],
                             "population_ratios_one_quarter_five_twelfths_one_quarter": [1.0, 5 / 3, 1.0]}

    # control: hand programs (parked, one pulse per committed journal version, one pulse per new remote reading)
    comparison = clock_receipt["separately_instrumented_readout_comparison"]
    terminal = comparison["terminal_roundtrip_exposure_pi_over_six"]
    programs = {"parked": 0, "one_pulse_per_commit": 1, "one_pulse_per_new_remote_origin": 3}
    first = {name: comparison["co_readout_controls"][name][1] for name in programs}
    assert all(first[name]["pulses_after_terminal_booking"] == pulses for name, pulses in programs.items())
    quadratures = {name: pulse_probabilities(np.array([terminal + pulses]), GAP)[0] for name, pulses in programs.items()}
    assert all(np.allclose(quadratures[name], first[name]["port_zero_probabilities"], atol=1e-11) for name in programs)
    counted = {name: np.array(first[name]["port_zero_clicks"]) / comparison["shots_per_quadrature_per_stop"] for name in programs}
    hands = {}
    for name, pulses in programs.items():
        started = evolve(generator, (terminal + pulses) * UNIT, load.astype(complex))
        _, gain, lines, _ = read_battery(generator, started)
        against = compare(owner_lines, lines, ratio["from_refined_centre"])
        hands[name] = {"hand_exposure_in_pulses": terminal + pulses,
                       "B_lines_one_to_one_with_ratio_times_O": against["one_to_one"],
                       "largest_grid_deviation_from_ratio_times_O": against["largest_grid_deviation"],
                       "largest_refined_deviation_from_ratio_times_O": against["largest_refined_deviation"],
                       "O_clock_quadratures_exact": quadratures[name].tolist(),
                       "O_clock_quadratures_counted_in_the_receipt": counted[name].tolist(),
                       "O_port_zero_load_click_probability": float(abs(started[0]) ** 2),
                       "B_grid_lines": [r["grid_line"] for r in lines],
                       "B_refined_centres": [r["refined_centre"] for r in lines],
                       "B_refined_gains": [r["refined_gain"] for r in lines]}
    names = list(programs)
    pairs = list(combinations(names, 2))
    centres = np.array([hands[n]["B_refined_centres"] for n in names])
    out["control_hand_programs"] = {
        "terminal_exposure_in_pulses": terminal, "programs": hands,
        "smallest_pairwise_separation_of_O_quadratures_exact": min(
            float(abs(quadratures[a] - quadratures[b]).max()) for a, b in pairs),
        "smallest_pairwise_separation_of_O_quadratures_counted": min(
            float(abs(counted[a] - counted[b]).max()) for a, b in pairs),
        "receipt_value": comparison["minimum_pairwise_Linf_empirical_click_probability_difference_at_first_commit"],
        "receipt_99pct_halfwidth": comparison["simultaneous_99pct_click_probability_halfwidth"],
        "B_grid_lines_equal_in_all_programs": all(hands[n]["B_grid_lines"] == hands[names[0]]["B_grid_lines"] for n in names),
        "largest_shift_of_a_B_refined_centre": float((centres.max(axis=0) - centres.min(axis=0)).max())}

    out["control_hand_programs"]["declared_after_this_control"] = (
        "B's reading for a load held for an unread hand exposure before the contact (average over the start phase)")
    out["control_hand_programs"]["phase_averaged_B"] = phase_averaged(generator, load, battery_lines)
    exact_lines = [float(g) for g, _ in exact["complete_cell"]["lines"]]
    out["control_hand_programs"]["largest_distance_of_a_refined_centre_from_an_exact_level_difference"] = {
        name: max(min(abs(c - t) for t in exact_lines) for c in hands[name]["B_refined_centres"]) for name in names}
    out["control_hand_programs"]["full_width_at_half_height_of_a_line"] = 0.8859 * 2 * pi / EXPOSURE

    # control: a common energy per unit of load
    base_scan = scans["complete_cell"]
    base_click = np.array(readings["complete_cell"]["O"]["click_probability"])
    common = {}
    for shift in (-5 * KAPPA, 4, 7):
        moved = generator + shift * np.eye(12)
        common[str(shift)] = {"largest_change_of_an_O_click_probability": float(abs(click_record(moved, PULSES, load) - base_click).max()),
                              "largest_change_of_a_B_rung_probability": float(abs(battery_scan(moved, load) - base_scan).max())}
    out["control_common_energy_per_load"] = common

    # planted failure: a battery whose rung label g is not linear in its rate on the booked exposure
    out["control_planted_curved_rung_label"] = {"rate_of_the_rung": "g (1 + 0.02 g)", **relabelled_battery(
        generator, load, owner_lines, owner_three, lambda g: g * (1 + 0.02 * g))}
    # a battery that runs 3 percent fast: the label stays linear in the rate, and the ratio takes up the scale
    out["control_battery_three_percent_fast"] = {"rate_of_the_rung": "1.03 g", **relabelled_battery(
        generator, load, owner_lines, owner_three, lambda g: 1.03 * g)}

    # diagnostic: two other declared contacts move no grid line (they change the gains)
    hop = np.zeros((12, 12))
    hop[0, 1] = hop[1, 0] = 1
    others = {}
    for name, contact in (("hop_between_ports_0_and_1", hop), ("projector_at_port_5", np.diag(np.eye(12)[5]))):
        other_gain = 1 - np.array([rung_reading(generator, g, load, contact=contact)[0] for g in GRID])
        kept, vetoed = find_lines(GRID, other_gain)
        others[name] = {"B_grid_lines": [float(GRID[i]) for i in kept], "gains": [float(other_gain[i]) for i in kept],
                        "vetoed": [float(GRID[i]) for i in vetoed],
                        "same_grid_lines_as_the_port_zero_contact": [float(GRID[i]) for i in kept]
                        == [r["grid_line"] for r in battery_lines]}
    out["other_declared_contacts"] = others

    # control: detuned battery; bound of Theorem 2 of the binding record above the highest line
    top = float(exact["complete_cell"]["levels"][-1])
    margin = 4.0 - top - STRENGTH
    out["control_detuned_battery"] = {
        "largest_gain_0p20_or_more_from_every_line": readings["complete_cell"]["B"]["largest_gain_0p20_or_more_from_every_line"],
        "gain_at_g_4p00": float(1 - base_scan[-1, 0]),
        "theorem_2_bound_at_g_4p00": 4 * STRENGTH ** 2 / margin ** 2,
        "theorem_2_blocks": {"a_minus_common": top, "c_minus_common": 4.0 - STRENGTH, "beta": STRENGTH}}

    # refinement: half strength, double exposure
    fine = dict(strength=STRENGTH / 2, exposure=2 * EXPOSURE)
    refinement = []
    for row in battery_lines:
        gap = min((g for g, _ in exact["complete_cell"]["lines"]), key=lambda g: abs(float(g) - row["refined_centre"]))
        centre, height = refine(generator, round(float(gap), 2), load, **fine)
        refinement.append({"line": str(gap), "centre_minus_exact_at_1_96_and_48pi": row["refined_centre"] - float(gap),
                           "centre_minus_exact_at_1_192_and_96pi": centre - float(gap), "gain_at_1_192_and_96pi": height})
    out["refinement"] = refinement

    # first-order closed form against the propagation at a weak contact
    weak = dict(strength=STRENGTH / 64, exposure=EXPOSURE)
    propagated = np.array([1 - rung_reading(generator, g, load, **weak)[0] for g in GRID])
    closed = np.array([first_order(generator, g, load, **weak) for g in GRID])
    out["first_order_check"] = {"strength": STRENGTH / 64,
                                "largest_difference_over_largest_gain": float(abs(propagated - closed).max() / closed.max())}

    # W: the registered weight
    out["W_registered_weight"] = {
        "ladder": {"rungs": MAX_WEIGHT + 1, "initial_rung": INITIAL_WEIGHT, "spacing": "half-unit",
                   "second_load_gap_half_units": 2},
        "weight_step_of_the_mass_section": [r for r in weight_receipt["results"]
                                            if r["input_at_assay_site"] == "charged" and r["destination_lower_bias_half_units"] == -2],
        "receipt_units": weight_receipt["units"],
        "registered_energy_models_on_the_one_load_sector": registered_models_on_one_load(),
        "declared_pricings": weight_ledger({name: [(g, float(g)) for g, _ in cell["lines"]] for name, cell in exact.items()})}

    # W with the registered seam survey of the chamber: squared load contrast and odd exchange parity on every seam,
    # evaluated on the port-zero frames, which are eigenspaces of the generator
    survey = {}
    for name, matrix in cells.items():
        open_seams = [seam for seam in CELL_SEAMS if name == "complete_cell" or (1 not in seam and 2 not in seam)]
        rows = []
        for weight, part in level_parts(matrix, load):
            odd = sum((part[a] - part[b]) ** 2 / 2 for a, b in open_seams)          # probability of an odd swap test
            contrast = sum(part[a] ** 2 + part[b] ** 2 for a, b in open_seams)      # squared load contrast one
            rows.append({"port_zero_weight": weight, "mean_odd_seams": float(odd), "mean_contrast_seams": float(contrast),
                         "level_of_the_generator": float(part @ matrix @ part)})
        survey[name] = {"frames": rows,
                        "largest_difference_level_minus_kappa_contrast_minus_odd": max(
                            abs(r["level_of_the_generator"] - KAPPA * r["mean_contrast_seams"] - r["mean_odd_seams"]) for r in rows),
                        "odd_seam_differences": sorted(float(b["mean_odd_seams"] - a["mean_odd_seams"])
                                                       for a, b in combinations(rows, 2))}
    out["W_seam_survey"] = survey

    # W as reader of mode populations (CLOCKS.md; CalibrationData.thermal of the four-law surface)
    cell = exact["complete_cell"]
    out["W_mode_populations"] = population_reading(cell["levels"], cell["weights"])
    out["W_mode_populations"]["load_at_a_uniformly_drawn_port"] = {
        "population_of_every_state": "1/12", "log_ratio_over_line_on_every_line": 0.0,
        "frame_populations": [str(sp.Rational(r, 12)) for r in (1, 3, 5, 3)]}
    out["W_mode_populations"]["dephased_clock_preparation"] = {
        "populations_uniform_and_slow": [float(abs(np.vdot(uniform, (uniform + bright) / sqrt(2))) ** 2),
                                         float(abs(np.vdot(bright, (uniform + bright) / sqrt(2))) ** 2)],
        "log_ratio_over_the_clock_line": 0.0}
    return out


if __name__ == "__main__":
    result = run()
    (HERE / "resonance.json").write_text(compact(result) + "\n")
    c = result["rate_ratio"]
    print("O lines:", [round(w, 9) for w in result["readings"]["complete_cell"]["O"]["lines"]])
    print("B lines:", [(r["grid_line"], round(r["refined_centre"], 6)) for r in result["readings"]["complete_cell"]["B"]["lines"]])
    print("ratio:", c["fixed_on_the_line_at_3"]["from_grid_line"], c["fixed_on_the_line_at_3"]["from_refined_centre"])
    print("held out:", c["held_out_five_lines"]["largest_grid_deviation"], c["held_out_five_lines"]["largest_refined_deviation"],
          c["criterion_grid_one_scan_step"], c["criterion_refined_half_step"])
    print("altered cell passes:", result["control_two_ports_disconnected"]["passes"])
    fast = result["control_battery_three_percent_fast"]
    print("battery 3 percent fast:", fast["ratio_fixed_on_the_line_of_O_at_3"], fast["held_out_largest_grid_deviation"],
          fast["held_out_largest_refined_deviation"], fast["criterion_grid_one_scan_step"], fast["criterion_refined_half_step"])
