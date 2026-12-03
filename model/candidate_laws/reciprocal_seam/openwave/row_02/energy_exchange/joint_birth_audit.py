"""Independently check the charged birth's connected detector and field-clock receipt."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term
from ...row_01.regional_moments import calibrated_turns
from ...row_04.address_reference.experiment import sign_effects
from ...row_04.flux_phase import gauss_residual, joint_sign_effects


HERE = Path(__file__).resolve().parent
SOURCE = (1597173417, 1597173422)
CAMERA_SHA = "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4"
WASM_SHA = "a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0"
AXES = ("XX", "XY", "YX", "YY", "ZZ")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def field_history(stock, calendar, size):
    electric = [Fraction(0)] * size
    magnetic = Fraction(0)
    position = 0
    history = []
    for hops in calendar:
        direction = 1 if hops >= 0 else -1
        for _ in range(abs(hops)):
            arrival = (position + direction) % size
            seam = position if direction == 1 else arrival
            term = swap_term(stock, 0, direction * electric[seam])
            electric[seam] = direction * term.flux
            require(term.right == stock and term.amplitude == 1, "Incomplete stock exchange")
            position = arrival
        quiet, = repair_terms(stock, 0, electric[position])
        require(quiet.flux == electric[position] and quiet.amplitude == 1, "Quiet return failed")
        magnetic -= sum(electric) / 3
        electric = [reading + magnetic / 3 for reading in electric]
        history.append([str(reading) for reading in [*electric, magnetic]])
    require(position == 0, "The moving stock did not return")
    return history


def audit_panel(panel, calendar, closed, size):
    coin, dwell = panel["coin"], panel["dwell"]
    terms = [term for term in repair_terms(0, 6, 0) if term.collar[0] == coin]
    labels, _ = joint_sign_effects(gauss_residual((0, 6, 0), CHARGE_THIRDS), CHARGE_THIRDS)
    signed = {axis: effects[2] - effects[0] for axis, effects in sign_effects().items()}
    indices, coefficients, terminal = [], [], []
    elapsed = dwell + len(calendar)
    e, b = Fraction(1), Fraction(0)
    for _ in range(elapsed):
        b -= 2 * e
        e += b / 3
    for term, arm in zip(terms, panel["outcomes"], strict=True):
        label = (term.left, term.right, term.flux)
        require(label in labels and list(label[:2]) == arm["reunionStocks"], "Wrong Gauss sector")
        require(term.collar[1] == arm["collar"] and str(term.flux) == arm["formingLinkFluxThirds"]
                and 2 * term.amplitude == arm["materialAmplitudeHalves"], "Changed birth term")
        indices.append(7 * term.left + term.right)
        coefficients.append(term.amplitude)
        history = field_history(term.left, [0] * dwell + calendar, size)
        require(history == arm["fieldHistory"] and history[-1] == arm["rimAndMagneticWord"],
                "Rim history differs from the independent circulation")
        require(arm["exchanges"] == sum(map(abs, calendar)) and arm["quietComparisons"] == elapsed,
                "Wrong enrolled operation counts")
        require(arm["clock"] == {"begin": ["1", "0"], "end": [str(e), str(b)], "elapsed": elapsed},
                "Independent field clock disagrees")
        require(arm["heldReferenceFluxThirds"] == ["-3", "-2", "-1"], "Changed compensator")
        terminal.append(history[-1])
    require((terminal[0] == terminal[1]) == closed == panel["fieldMatches"], "Wrong field overlap")
    vector = sp.Matrix(coefficients)
    probability = (vector.H * vector)[0]
    require(probability == sp.Rational(str(panel["coinProbability"])) == sp.Rational(1, 2), "Wrong coin weight")
    density = vector * vector.H / probability
    reduced = sp.diag(*density.diagonal())
    intact = density if closed else reduced
    turn = sp.diag(1, sp.I)
    for name, state in (("joint", intact), ("suppliedQuarterTurn", turn * intact * turn.H),
                        ("unreadFormingLink", reduced)):
        correlations = {axes: sp.trace(sp.kronecker_product(signed[axes[0]], signed[axes[1]])
                                       .extract(indices, indices) * state) for axes in AXES}
        require(correlations == panel["comparison"][name], "Incorrect connected signs on " + name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=HERE.parents[6] / "large-defect-collider")
    args = parser.parse_args()
    receipt = json.loads((HERE / "joint-birth-clock.json").read_bytes())
    surface = args.ldc / "docs/LSS"
    camera = (surface / "data/player-electric/face.json").read_bytes()
    require(sha256(camera).hexdigest() == receipt["cameraSha"] == CAMERA_SHA and
            sha256((surface / "engine/lss.wasm").read_bytes()).hexdigest() == receipt["wasmSha"] == WASM_SHA,
            "Different local camera or gate")
    packet = json.loads(camera)
    require(receipt["release"] == packet["release"] == "20261203-electric-seams-v1"
            and receipt["run"] == packet["run"] == "level202-r3000", "Different run")
    rows = {row[0]: row for row in packet["nodes"]}
    require(receipt["formationOwners"] == list(SOURCE) and receipt["rim"][0] == SOURCE[0]
            and receipt["calendar"] == [3, -7, 7, -3], "Different source or itinerary")
    require(set((p["coin"], p["dwell"]) for p in receipt["panels"]) == {(c, d) for c in (0, 1) for d in (0, 5, 10)}
            and len(receipt["panels"]) == 6, "Missing or duplicate closed observations")
    for cycle in (receipt["rim"], receipt["clockFace"]):
        for a, b in zip(cycle, cycle[1:] + cycle[:1]):
            slot = rows[a][4].index(b)
            reverse = rows[a][5][slot]
            require(rows[b][4][reverse] == a and rows[b][5][reverse] == slot and
                    rows[a][6][slot] >> 4 != 3, "Missing enrolled reciprocal gateway")
    for panel in receipt["panels"]:
        audit_panel(panel, receipt["calendar"], True, len(receipt["rim"]))
    audit_panel(receipt["openedRimControl"], [3, -7, -3, 7], False, len(receipt["rim"]))

    slot = rows[SOURCE[0]][4].index(SOURCE[1])
    port = rows[SOURCE[0]][3][slot]
    reverse = rows[SOURCE[0]][5][slot]
    require(port == 10 and rows[SOURCE[0]][7][slot] == rows[SOURCE[1]][7][reverse] == 20
            and rows[SOURCE[1]][4][reverse] == SOURCE[0] and rows[SOURCE[1]][5][reverse] == slot
            and [rows[SOURCE[0]][6][slot], rows[SOURCE[1]][6][reverse]] == [24, 18]
            and [rows[SOURCE[0]][8][slot], rows[SOURCE[1]][8][reverse]] == [-3, 3],
            "Different native formation or orientation")
    commands, _, _ = calibrated_turns()
    for sign, command in zip((1, -1), commands[2 * port:2 * port + 2], strict=True):
        # Select total paired charge without asking which endpoint held the lower.
        upper, lower = command[0, 0], -command[1, 1]
        accepted = (abs(upper)**2 + abs(lower)**2) / 2
        cross = upper.conjugate() * lower / accepted
        np.testing.assert_allclose([accepted, cross.real, -cross.imag],
                                   [0.981484819, -0.9012262, sign * 0.433349], atol=1e-6, rtol=0)
    print("Verified six closed joint birth panels and one open control on XX, XY, YX, YY and ZZ.")
    print("Signed port-10 control: paired-charge acceptance 0.981485, XX -0.901226, XY ±0.433349.")


if __name__ == "__main__":
    main()
