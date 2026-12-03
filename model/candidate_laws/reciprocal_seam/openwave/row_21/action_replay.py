"""Attach native one-cell flux readings and current receipts to the finite field action."""

from fractions import Fraction
from itertools import pairwise
import json
from pathlib import Path
import re

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import ElectricField, repair_terms, swap_term
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP

from ..row_01.regional_moments import calibrated_turns
from ..row_01.seam_field.measure import DONOR, H, HOME, MOVE_AT, carrier


ROOT = Path(__file__).resolve().parents[5]
LEAN_TO_NATIVE = (0, 1, 5, 7, 11, 9, 10, 8, 4, 6, 2, 3)
LAST_STEP = 9


def lean_chart(native_edges, native_faces):
    p = LEAN_TO_NATIVE
    source = (ROOT / "Lean/Screen/LocalFaceMaxwellAction.lean").read_text()
    vertices = source.split("def faceVertices :", 1)[1].split("/--", 1)[0]
    faces = [tuple(map(int, m)) for m in re.findall(r"\((\d+), (\d+), (\d+)\)", vertices)]
    assert {tuple(sorted(p[a] for a in face)) for face in faces} == set(native_faces)
    oriented = [tuple(pairwise((*face, face[0]))) for face in faces]
    edges = sorted({tuple(sorted(e)) for face in oriented for e in face})
    chart_edges = [(p[a], p[b]) for a, b in edges]
    assert {tuple(sorted(e)) for e in chart_edges} == set(native_edges)
    assert (len(faces), len(edges)) == (20, 30)
    curl = np.array([[int(e in face) - int(e[::-1] in face) for e in edges] for face in oriented])
    boundary = np.array([[int(b == v) - int(a == v) for a, b in edges] for v in range(12)])
    assert np.count_nonzero(boundary @ curl.T) == 0
    return chart_edges, boundary, curl


def check_action(readings, charge, current, boundary, curl, chart_edges, release):
    zero_field = np.full(30, Fraction(0), dtype=object)
    potentials = [zero_field]
    for row in readings:
        potentials.append(potentials[-1] - H * row)
    magnetic = [curl @ potential for potential in potentials]
    assert all(np.array_equal(boundary @ e, q) for e, q in zip(readings, charge, strict=True))
    for n, j in enumerate(current[:-1]):
        e, e_next = readings[n:n + 2]
        assert np.array_equal(e_next - e, H * (curl.T @ magnetic[n + 1] - j))

    energy = [(e @ e + magnetic[n] @ magnetic[n + 1]) / 2 for n, e in enumerate(readings)]
    changes = [b - a for a, b in pairwise(energy)]
    for n, (change, j) in enumerate(zip(changes, current[:-1], strict=True)):
        assert change == -H * ((readings[n] + readings[n + 1]) @ j) / 2

    def window(A, phi):
        result = Fraction(0)
        for n, (q, j) in enumerate(zip(charge, current, strict=True)):
            e = -(A[n + 1] - A[n]) / H - boundary.T @ phi[n]
            b = curl @ A[n + 1]
            result += H * ((e @ e - b @ b) / 2 + j @ A[n + 1] + q @ phi[n])
        return result

    # Centered differences of the quadratic action at the actual current
    # events give an independent check on the field and port variations.
    edge_indices = {frozenset(e): i for i, e in enumerate(chart_edges)}
    A = np.array(potentials, dtype=object)
    phi = np.full((len(charge), 12), Fraction(0), dtype=object)
    for tick, ends in ((1, (DONOR, HOME)), (MOVE_AT, (HOME, release))):
        shift = np.zeros_like(A)
        shift[tick, edge_indices[frozenset(ends)]] = 1
        assert window(A + shift, phi) == window(A - shift, phi)
    for tick, port in ((0, DONOR), (1, HOME), (MOVE_AT, release)):
        shift = np.zeros_like(phi)
        shift[tick, LEAN_TO_NATIVE.index(port)] = 1
        assert window(A, phi + shift) == window(A, phi - shift)

    return {"initial_staggered_field_energy": energy[0],
            "field_energy_changes": {n: change for n, change in enumerate(changes, 1) if change}}


def replay():
    native_edges, native_faces, _, _, release, reference, _, _ = carrier()
    _, _, electric_units = calibrated_turns()
    chart_edges, boundary, curl = lean_chart(native_edges, native_faces)
    source_index = {frozenset(e): i for i, e in enumerate(chart_edges)}
    arms = {}
    for name, daughter, moved in (
        ("charged_parked", WEAK_DOWN, False), ("charged_moved", WEAK_DOWN, True),
        ("neutral_at_launch", WEAK_UP, False),
    ):
        field = ElectricField(native_edges, {(DONOR, reference): -3}, faces=native_faces)
        matter = dict.fromkeys(range(12), WEAK_UP)
        matter[DONOR], matter[HOME] = DOUBLE, VACANT
        readings, charge, current = [], [], []
        for tick in range(LAST_STEP + 1):
            j = np.full(30, Fraction(0), dtype=object)
            if tick:
                field.step(H)
            if tick == 1 or (moved and tick == MOVE_AT):
                a, b = (DONOR, HOME) if tick == 1 else (HOME, release)
                old = field.read(a, b)
                if tick == 1:
                    term = next(t for t in repair_terms(DOUBLE, VACANT, old) if t.right == daughter)
                else:
                    term = swap_term(matter[a], matter[b], old)
                matter[a], matter[b] = term.left, term.right
                field.apply_term(a, b, term)
                slot = source_index[frozenset((a, b))]
                sign = 1 if chart_edges[slot] == (a, b) else -1
                j[slot] = Fraction(sign * (term.flux - old), 3) / H
            if tick:
                current.append(j)
            readings.append(np.array([-Fraction(field.read(a, b), 3) for a, b in chart_edges], dtype=object))
            charge.append(np.array([Fraction(1) if a == reference else Fraction(electric_units[matter[a]], 3)
                                    for a in LEAN_TO_NATIVE], dtype=object))
        current.append(np.full(30, Fraction(0), dtype=object))
        arms[name] = check_action(readings, charge, current, boundary, curl, chart_edges, release)
    assert [arms[name]["field_energy_changes"].get(1, 0) for name in arms] == [Fraction(4, 9), Fraction(4, 9), 0]
    return {"lean_to_native_ports": LEAN_TO_NATIVE, "last_face_step": LAST_STEP, "field_action_arms": arms}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, default=str))
