"""Second method for O's lines (row 03, resonance on one cell): cosine Prony in 60-digit arithmetic.

From the RER root, with NumPy, SciPy and mpmath:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/cell_resonance/prony_check.py

O's click probabilities at the 33 consecutive pulses 0..32 obey p(n) = sum_l a_l cos(theta_l n), with theta = 0 for
the constant. With x_l = 2 cos(theta_l) and C_m(x) = 2 T_m(x/2), every polynomial Q = sum_m q_m C_m that vanishes at
all x_l gives sum_m q_m (p(n+m) + p(n-m)) = 0 for all n. The number of cosines is the smallest M for which these
equations have a solution, read from a singular value; the lines are the roots of Q. No frequency is searched and no
start value is used. The generator is written here from the seam list and compared with the registered chamber.
Writes prony-check.json beside this file.
"""
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

from mpmath import mp, mpf, matrix, eigsy, svd_r, polyroots, acos, cos, pi, sqrt, lu_solve, fabs

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
from model.executable_model.carrier import CELL_SEAMS  # noqa: E402
from model.experiments.joined_seam.replay import KAPPA  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.tag_phase import chamber  # noqa: E402

mp.dps = 60
PULSES = 33
INPUTS = ("model/executable_model/carrier.py", "model/experiments/joined_seam/replay.py",
          "model/candidate_laws/reciprocal_seam/openwave/row_02/energy_exchange/tag_phase.py")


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


def generator(seams):
    h = matrix(12, 12)
    for a, b in seams:
        h[a, a] += KAPPA + mpf(1) / 2
        h[b, b] += KAPPA + mpf(1) / 2
        h[a, b] -= mpf(1) / 2
        h[b, a] -= mpf(1) / 2
    registered = chamber(seams)
    assert all(h[i, j] == mpf(float(registered[i, j])) for i in range(12) for j in range(12))
    return h


def click_record(h):
    values, vectors = eigsy(h)
    weights = [vectors[0, k] ** 2 for k in range(12)]
    record = []
    for n in range(PULSES):
        t = n * pi / 6
        re = sum(w * cos(e * t) for w, e in zip(weights, values))
        im = sum(w * mp.sin(e * t) for w, e in zip(weights, values))
        record.append(re ** 2 + im ** 2)
    return record


def click_at(h, pulses):
    values, vectors = eigsy(h)
    weights = [vectors[0, k] ** 2 for k in range(12)]
    return [sum(w * cos(e * n * pi / 6) for w, e in zip(weights, values)) ** 2
            + sum(w * mp.sin(e * n * pi / 6) for w, e in zip(weights, values)) ** 2 for n in pulses]


def residual_of_list(pulses, record, lines):
    """Largest residual of the best constant-plus-cosines model with the given lines on the given exposures."""
    design = matrix([[mpf(1)] + [cos(w * n * pi / 6) for w in lines] for n in pulses])
    amplitudes = lu_solve(design, matrix(record))
    return max(fabs(sum(design[i, k] * amplitudes[k] for k in range(len(lines) + 1)) - record[i])
               for i in range(len(pulses))), [amplitudes[k] for k in range(len(lines) + 1)]


def symmetric_sums(p, order):
    rows = range(order, PULSES - order)
    return matrix([[(2 * p[n] if m == 0 else p[n + m] + p[n - m]) for m in range(order + 1)] for n in rows])


def prony(p):
    trail = []
    for order in range(1, PULSES // 3 + 1):
        system = symmetric_sums(p, order)
        _, singular, right = svd_r(system)
        trail.append(singular[len(singular) - 1] / singular[0])
        if trail[-1] < mpf(10) ** -40:
            break
    else:
        raise RuntimeError("no closing order")
    q = [right[order, m] for m in range(order + 1)]          # null vector: last right singular vector
    # Q(x) = sum_m q_m C_m(x) in powers of x, with C_0 = 2, C_1 = x, C_{m+1} = x C_m - C_{m-1}
    basis = [[mpf(2)], [mpf(0), mpf(1)]]
    for m in range(2, order + 1):
        nxt = [mpf(0)] + basis[-1]
        for i, c in enumerate(basis[-2]):
            nxt[i] -= c
        basis.append(nxt)
    poly = [mpf(0)] * (order + 1)
    for m in range(order + 1):
        for i, c in enumerate(basis[m]):
            poly[i] += q[m] * c
    roots = polyroots(poly[::-1], maxsteps=2000, extraprec=400)
    assert all(fabs(r.imag) < mpf(10) ** -30 for r in roots)
    angles = sorted(acos(r.real / 2) for r in roots)
    assert fabs(angles[0]) < mpf(10) ** -15                      # the constant
    design = matrix([[cos(a * n) for a in angles] for n in range(PULSES)])
    amplitudes = lu_solve(design, matrix(p))
    residual = max(fabs(sum(design[n, k] * amplitudes[k] for k in range(len(angles))) - p[n]) for n in range(PULSES))
    return {"cosines_with_the_constant": order, "smallest_over_largest_singular_value_by_order": trail,
            "lines": [a * 6 / pi for a in angles[1:]], "amplitudes": [amplitudes[k] for k in range(1, len(angles))],
            "constant": amplitudes[0], "largest_residual": residual}


def run():
    five = sqrt(5)
    closed_forms = {
        "complete_cell": [(five - 1) / 2, (5 - five) / 2, (1 + five) / 2, five, mpf(3), (5 + five) / 2],
        "ports_1_and_2_disconnected": [mpf(1) / 2, (five - 1) / 2, 2 - five / 2, five / 2, (1 + five) / 2, mpf(2), five,
                                       mpf(5) / 2, 2 + five / 2]}
    seams = {"complete_cell": CELL_SEAMS,
             "ports_1_and_2_disconnected": [s for s in CELL_SEAMS if 1 not in s and 2 not in s]}
    out = {"release": "one cell, exact; no run file is read (current Reciprocal Seam release 20261203-electric-seams-v1)",
           "seed": "none: every reading is an exact probability", "digits": mp.dps,
           "inputs_sha256": {name: sha256((ROOT / name).read_bytes()).hexdigest() for name in INPUTS}
           | {"choices.json": sha256((HERE / "choices.json").read_bytes()).hexdigest()},
           "cells": {}}
    for name, open_seams in seams.items():
        record = click_record(generator(open_seams))
        found = prony(record)
        exact = closed_forms[name]
        assert len(found["lines"]) == len(exact)
        out["cells"][name] = {
            "click_probability_pulses_0_to_32": [mp.nstr(x, 30) for x in record],
            "cosines_with_the_constant": found["cosines_with_the_constant"],
            "smallest_over_largest_singular_value_by_order": [mp.nstr(x, 5) for x in found["smallest_over_largest_singular_value_by_order"]],
            "lines": [mp.nstr(x, 40) for x in found["lines"]],
            "amplitudes": [mp.nstr(x, 30) for x in found["amplitudes"]], "constant": mp.nstr(found["constant"], 30),
            "largest_residual": mp.nstr(found["largest_residual"], 5),
            "largest_distance_to_the_closed_forms": mp.nstr(max(fabs(a - b) for a, b in zip(found["lines"], exact)), 5)}
    # the withdrawn exposures of the release: the seven-line list that O's fit of free sign returns reproduces the
    # same 33 click probabilities as the list of the generator, with one negative amplitude
    withdrawn = json.loads((HERE / "choices.json").read_text())["owner_O"]["first_choice_withdrawn"][
        "exposures_in_pulses_of_pi_over_6"]
    record = click_at(generator(CELL_SEAMS), withdrawn)
    other = [(five - 1) / 2, five, (7 - five) / 2, (3 + five) / 2, mpf(3), (7 + five) / 2, (13 - five) / 2]
    own, _ = residual_of_list(withdrawn, record, closed_forms["complete_cell"])
    alternative, amplitudes = residual_of_list(withdrawn, record, other)
    control, _ = residual_of_list(list(range(PULSES)), click_at(generator(CELL_SEAMS), range(PULSES)), other)
    out["withdrawn_release_exposures"] = {
        "pulses": withdrawn, "pulses_modulo_12": sorted({n % 12 for n in withdrawn}),
        "lines_of_the_generator_largest_residual": mp.nstr(own, 5),
        "alternative_list": [mp.nstr(x, 20) for x in other],
        "alternative_list_closed_forms": ["(sqrt5-1)/2", "sqrt5", "(7-sqrt5)/2", "(3+sqrt5)/2", "3", "(7+sqrt5)/2",
                                          "(13-sqrt5)/2"],
        "alternative_list_amplitudes_with_constant_first": [mp.nstr(x, 20) for x in amplitudes],
        "alternative_list_largest_residual": mp.nstr(alternative, 5),
        "alternative_list_largest_residual_on_pulses_0_to_32": mp.nstr(control, 5)}
    return out


if __name__ == "__main__":
    result = run()
    (HERE / "prony-check.json").write_text(compact(result) + "\n")
    for name, cell in result["cells"].items():
        print(name, cell["cosines_with_the_constant"], [x[:14] for x in cell["lines"]], cell["largest_distance_to_the_closed_forms"])
