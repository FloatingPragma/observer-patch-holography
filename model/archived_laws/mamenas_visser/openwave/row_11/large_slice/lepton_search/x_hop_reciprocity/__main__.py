"""Replay the archived X loop with a joint, reciprocal hop-work comparison."""

import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Rational, eye, ones, zeros

from model.executable_model.carrier import cell

from .....row_20.comparison_green.instrument import lean_labels
from ..direct_x_arrival import booking, signed_generator
from ..dressed_flux.__main__ import STEP, geometry
from ..persistent_x_loop.__main__ import (
    archive_panels, branch_instrument, graph_meters, lab, visit_permutations,
)
from ..x_loop_work.__main__ import (
    SIGNS, TOL, field_read, itinerary,
)


OUT = Path(__file__).with_name("receipt.json")
MINIMUM_TESTED_GAIN = Fraction(19, 60)


def exact_field_path(hops, boundary, curl):
    """Read load, field energy and midpoint work on every booked face."""
    b, c = (Matrix(np.asarray(matrix, dtype=int).tolist()) for matrix in (boundary, curl))
    h = Rational(str(STEP))
    vertex = eye(b.rows)
    uniform = ones(b.rows, 1) / b.rows
    laplace = c.T * c
    e0 = b.T * (b * b.T + ones(b.rows) / b.rows).inv() * (vertex[:, 8] - uniform)
    a0 = zeros(b.cols, 1)
    a1 = -h * e0
    energy = e0.dot(e0) / 2
    hits = []
    for step, (source, receiver) in enumerate(hops):
        displacement = zeros(b.cols, 1)
        if source != receiver:
            edge = tuple(sorted((source, receiver)))
            displacement[lab.law.LABELLING.index(edge)] = 1 if source < receiver else -1
        assert b * displacement == vertex[:, receiver] - vertex[:, source]
        current = -displacement / h
        a2 = 2 * a1 - a0 + h**2 * (current - laplace * a1)
        before, after = (a0 - a1) / h, (a1 - a2) / h
        assert b * after == vertex[:, receiver] - uniform
        new_energy = (after.dot(after) + (c * a1).dot(c * a2)) / 2
        work = -h * (before + after).dot(current) / 2
        assert new_energy - energy == work
        if source != receiver:
            hits.append((step, Fraction(work)))
        else:
            assert work == 0
        a0, a1, energy = a1, a2, new_energy
    return hits, Fraction(energy - e0.dot(e0) / 2)


def exact_shell_read(gap):
    """Read the reversal parity and transferred load from the same two arms."""
    # The two arms use the same initial field and material history. Swap them
    # only in a degenerate total-energy shell. The identity is the blank.
    reversal = eye(2) if gap else Matrix([[0, 1], [1, 0]])
    energy = Matrix.diag(0, gap)
    assert reversal.T * reversal == eye(2) and reversal * energy == energy * reversal
    input_arm = Matrix([1, 0])
    read = {}
    for sign in (1, -1):
        output = (eye(2) + sign * reversal) * input_arm / 2
        for moved, amplitude in enumerate(output):
            if amplitude:
                read[(sign, moved)] = Fraction(amplitude**2)
    assert sum(read.values()) == 1
    return read


def supplied_gate(gains, tag_words, control):
    """Join parity, moved load and both work records, stopping on refusal."""
    prefix_energy = [Fraction(0), gains[0], sum(gains[:2]), sum(gains)]
    bank = [prefix_energy[-1] - energy for energy in prefix_energy]
    controller = [Fraction(0)] * 4
    if control == "late":
        bank[1:3] = [bank[0]] * 2
        controller = [prefix_energy[2] - energy - level + bank[0]
                      for energy, level in zip(prefix_energy, bank, strict=True)]
    if control == "detuned":
        bank[1] += Fraction(1, 40)
    if control == "blank":
        bank = [bank[0]] * 4
    if control == "stop":
        bank[-1] = bank[-2]
    active = {(): Fraction(1)}
    stopped = []
    for i, work in enumerate(gains):
        material_debit = bank[i] - bank[i + 1]
        controller_debit = controller[i] - controller[i + 1]
        comparison = exact_shell_read(work - material_debit - controller_debit)
        for (sign, moved), weight in comparison.items():
            if not moved:
                stopped.extend((word + (sign,), i, count * weight) for word, count in active.items())
        active = {
            word + (sign,): count * weight
            for word, count in active.items()
            for (sign, moved), weight in comparison.items()
            if moved
        }
    events = [(word, 3, weight) for word, weight in active.items()] + stopped
    assert sum(weight for _, _, weight in events) == 1
    assert all(prefix_energy[i] == bank[0] - bank[i] + controller[0] - controller[i]
               for _, i, _ in events)
    max_debit = max(controller[0] - controller[i] for _, i, _ in events)
    departures = [sum(weight for _, i, weight in events if i == step) for step in range(4)]
    full = {word: weight for word, i, weight in events if i == 3}
    joint_x = sum(full[word] * tag_words[word] for word in full)
    return {
        "bank_level_on_each_offered_prefix": list(map(str, bank)),
        "field_gain_by_completed_crossings": list(map(str, prefix_energy)),
        "probability_by_completed_crossings": list(map(str, departures)),
        "probability_per_completed_parity_word": {
            "".join("+" if sign > 0 else "-" for sign in word): str(weight)
            for word, weight in full.items()
        },
        "joint_full_arrival_and_X_probability": str(joint_x),
        "controller_maximum_interim_draw": str(max_debit),
        "controller_net_draw_on_full_arrival": str(controller[0] - controller[-1]) if full else None,
    }


def run():
    panels, archive = archive_panels()
    boundary, curl, _ = geometry(lean_labels(cell()))
    _, _, turn, calibration = booking()
    clock, _ = signed_generator(calibration, turn)
    np.testing.assert_allclose(clock, [clock[0], 0, -clock[0]], atol=TOL, rtol=0)
    assert clock[0] < 0
    _, rhs, divergence = graph_meters()
    permutations = visit_permutations()
    unpaid = [history for history in product(range(3), repeat=4)
              if any(a <= b for a, b in zip(history, history[1:]))]
    assert len(unpaid) == 3**4
    rows = []
    for sweep, orientation, incoming, visits in panels:
        hops, _ = itinerary(visits, SIGNS[0])
        hits, total = exact_field_path(hops, boundary, curl)
        steps, gains = zip(*hits, strict=True)
        floating = field_read(hops, STEP, boundary, curl)
        np.testing.assert_allclose(
            list(map(float, gains)), floating["midpoint_work_on_each_hop"], atol=TOL, rtol=0,
        )
        assert total == sum(gains) and len(gains) == 3 and min(gains) >= MINIMUM_TESTED_GAIN
        for end, (step, _) in enumerate(hits):
            port = hops[step][0]
            parked = hops[:step] + [(port, port)] * (len(hops) - step)
            assert exact_field_path(parked, boundary, curl)[1] == sum(gains[:end])
        assert all(itinerary(visits, word)[0] == hops for word in SIGNS)
        tags = {}
        for stock in ("x", "y"):
            original = branch_instrument(incoming, visits, orientation, "dressed", stock,
                                         permutations, rhs, divergence)
            assert max(original["Gauss_mismatch_by_appointment"]) == 0
            words = original["whole_parity_word_face_and_x_reads"]
            assert all(traveled == 1/64 for _, traveled, _ in words)
            tags[stock] = {tuple(word): Fraction(match) / Fraction(traveled)
                           for word, traveled, match in words}
        assert set(tags["x"].values()) == {1} and set(tags["y"].values()) == {0}
        controls = {name: supplied_gate(gains, tags["y" if name == "orthogonal" else "x"], name)
                    for name in ("matched", "blank", "detuned", "stop", "late", "orthogonal")}
        assert controls["matched"]["joint_full_arrival_and_X_probability"] == "1/8"
        assert controls["matched"]["controller_maximum_interim_draw"] == "0"
        assert controls["late"]["controller_net_draw_on_full_arrival"] == "0"
        assert controls["late"]["controller_maximum_interim_draw"] == str(sum(gains[:2]))
        assert controls["stop"]["probability_by_completed_crossings"] == ["1/2", "1/4", "1/4", "0"]
        assert controls["orthogonal"]["probability_by_completed_crossings"][-1] == "1/8"
        assert all(controls[name]["joint_full_arrival_and_X_probability"] == "0"
                   for name in ("blank", "detuned", "stop", "orthogonal"))
        rows.append({
            "sweep": sweep, "orientation": orientation, "hop_indices_zero_based": steps,
            "field_gains_on_three_hops": list(map(str, gains)),
            "field_gains_decimal": list(map(float, gains)),
            "three_rung_histories_with_at_least_one_unpaid_hop": len(unpaid),
            "minimum_single_hop_deficit_in_three_rung_clock_only": str(min(gains)),
            "supplied_comparisons": controls,
        })
    return {
        "archive": archive, "held_clock_calibration": calibration,
        "three_clock_rungs_radians_per_reference_service": np.round(clock, 12).tolist(),
        "supplied_field_step_model_units": STEP, "sweeps": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(report)
    elif OUT.read_text() != report:
        raise SystemExit("Joint X load, field and reciprocal work reads differ from the receipt")
    print("Verified three ordered X hop-work gains and six exact reciprocal arrival controls.")
