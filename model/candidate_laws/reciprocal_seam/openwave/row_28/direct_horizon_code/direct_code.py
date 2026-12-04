"""Exact local public code on current Level 202 wiring, not a horizon code."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import json

from model.candidate_laws.reciprocal_seam.openwave.row_29.two_clock_line.receive_line import (
    acquire, project, subtract,
)
from model.candidate_laws.reciprocal_seam.openwave.row_29.layer2_receiver.native_line import (
    MANIFEST, RELEASE, choose_layout, require,
)
from model.candidate_laws.reciprocal_seam.openwave.row_29.spatial_carrier import source

HERE = Path(__file__).resolve().parent
ARCHIVE = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations")
# Frozen output only. Neither reader sees the winding command, the other tap
# or the carrier's whole field. The tick numbers are field operations.
WINDOWS = {
    "early_five": ((1, 2, 3, 4, 5), 1, 3),
    "late_five": ((12, 13, 14, 15, 16), 1, 14),
    "sparse_five": ((10, 12, 14, 16, 18), 2, 14),
}
SYMBOLS = (-1, 0, 1)


def sewn_controls(chart, state, faces, taps, expected):
    """Two writes sharing the middle face; classify the actual reader, not ports."""
    left, _, right = faces
    readouts = {}
    for window, (indices, spacing, center) in WINDOWS.items():
        readouts[window] = []
        for index, seam in enumerate(taps):
            selected = set(indices)
            zero = acquire(chart, state, {}, seam, selected)
            u = subtract(acquire(chart, state, {left: 1}, seam, selected), zero)
            v = subtract(acquire(chart, state, {right: 1}, seam, selected), zero)
            # A predeclared pivot rule uses only the two separate basis arms.
            pivot = next((i, j) for i, j in combinations(indices, 2)
                         if u[i]*v[j] != u[j]*v[i])
            i, j = pivot
            det = u[i]*v[j] - u[j]*v[i]
            ref = expected[center] * (-1 if index else 1)
            classes = {}
            recovered = []
            for a, b in product(SYMBOLS, repeat=2):
                weights = {f: m for f, m in ((left,a),(right,b)) if m}
                trace = subtract(acquire(chart, state, weights, seam, selected), zero)
                require(all(trace[t] == a*u[t] + b*v[t] for t in indices),
                        "Joined arms violated held superposition prediction")
                est = ((v[j]*trace[i] - v[i]*trace[j])/det,
                       (u[i]*trace[j] - u[j]*trace[i])/det)
                require(est == (a,b), "Local full trace failed to recover both words")
                odd = project(trace, spacing)[center] / ref
                require(odd == a-b, "Odd projection not the predicted difference")
                classes.setdefault(str(odd), []).append([a,b])
                recovered.append({"decoded_pair": [a,b], "local_contrast": trace})
            require(len(classes)==5 and len(recovered)==9, "Wrong joined support count")
            readouts[window].append({"seam": seam, "calibration_steps": [i,j],
                "nonzero_determinant": det, "basis_left": u, "basis_right": v,
                "odd_equivalence_classes": classes, "full_trace_recovery": recovered})
    return {"scope": "Two admitted winding controls used sequentially with the same returned stock on overlapping apertures; not independent physical sources.",
            "full_trace_individual_zero_error_capacity_messages": 9,
            "odd_only_individual_or_joint_zero_error_capacity_messages": 5,
            "full_trace_decodes": sum(9*len(row) for row in readouts.values()),
            "windows": readouts}

def run(archive):
    chart, faces, _, taps, wiring = choose_layout(archive)
    state = source(chart)
    source_face = faces[0]
    # Fixed recurrence proven from native incidence. The near amplitude
    # at 3 and 4 comes from the already deposited, separate calibration.
    expected = {3: Q(-7, 9), 4: Q(8, 27)}
    for n in range(5, 19):
        expected[n] = Q(4, 3)*expected[n-1] - expected[n-2]
    output = {}
    for window, (indices, spacing, center) in WINDOWS.items():
        output[window] = []
        for idx, seam in enumerate(taps):
            blank = acquire(chart, state, {}, seam, set(indices))
            # Geometric orientation is frozen. Same sign label decoded at
            # both ends of this odd mode, not agreement imposed by pooling.
            ref = expected[center] * (-1 if idx else 1)
            require(ref != 0, "Invisible declared code")
            outputs = {}
            words = []
            for m in SYMBOLS:
                signal = acquire(chart, state, {source_face: m} if m else {}, seam, set(indices))
                datum = project(subtract(signal, blank), spacing)[center]
                decoded = datum / ref
                require(decoded == m, "Held decoding failed")
                outputs[str(m)] = datum
                words.append({"label_written_and_read": m, "retained_increments": {
                    str(t): signal[t]["increment"] for t in indices}, "projected": datum})
            require(len(set(outputs.values())) == len(SYMBOLS), "Confusable words")
            # Out-of-menu control: a nonzero field with no value on the
            # target line. The code does not identify arbitrary launches.
            dark = acquire(chart, state, {faces[1]: 1}, seam, set(indices))
            contrast = subtract(dark, blank)
            require(any(contrast.values()) and project(contrast, spacing)[center] == 0,
                    "Blind control not distinguished as specified")
            repetitions = {}
            for m in (-9, -3, -2, 2, 3, 9):
                # prepare_wave repeats the actual circuit |m| times. It
                # checks that stock and divergence are restored, not energy.
                signal = acquire(chart, state, {source_face: m}, seam, set(indices))
                datum = project(subtract(signal, blank), spacing)[center]
                require(datum == m*ref, "Repeated winding changed the line rule")
                repetitions[str(m)] = datum
            output[window].append({"seam": seam, "sample_ids": indices,
                 "reference": ref, "parked_increments": {
                     str(t): blank[t]["increment"] for t in indices}, "words": words,
                 "off_menu_middle_face_nonzero_raw_and_zero_selected": True,
                 "held_repeat_windings": repetitions})
    return {"release": RELEASE, "manifest_sha256": MANIFEST, "wiring_sha256": wiring,
            "no_raw_origin_word_used": True,
            "arbitrary_exact_circuit_repetition_without_a_resource_bound": "Additional model control, not a physical admissibility assertion. Each winding adds the same loop flux, so signed repeats up to K give 2K+1 distinguishable words after every registered window.", "source_face": chart.faces[source_face],
            "single_use_zero_error_capacity_under_declared_menu_messages": 3,
            "individual_recovery_every_authorized_read_window": True,
            "checked_individual_decodes": sum(len(v)*len(SYMBOLS) for v in output.values()),
            "source_options": "park, one positive wind, one negative wind of native stock; always restore stock and then use free electric update",
            "scope": "Commissioned one-write, known cadence, matched parked calibration. This is not an autonomous write/retention proof for the whole screen.",
            "controls": output,
            "sewn_two_write_control": sewn_controls(chart, state, faces, taps, expected)}


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=ARCHIVE)
    args = p.add_mutually_exclusive_group()
    args.add_argument("--verify", action="store_true")
    args.add_argument("--write", action="store_true")
    a = p.parse_args()
    result = json.dumps(run(a.archive), default=str, indent=2, allow_nan=False) + "\n"
    target = HERE / "finite-field-code.json"
    if a.verify:
        require(result == target.read_text(), "Code replay changed")
        print("Verified 18 single-write and 54 joined-write decodes, five odd-only classes and 36 repeated-winding controls.")
    elif a.write:
        target.write_text(result)
    else:
        print(result, end="")
