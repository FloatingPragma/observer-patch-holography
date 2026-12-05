"""The turn records of outcome_law.py against the registered terminal pair reader, and both reflected arms on the
registered pulses and the registered reader alone.

From the RER root, with NumPy and SciPy (the registered import needs SciPy); run outcome_law.py first:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/mirror_birth/registered_reader_check.py

Registered code only: operator_state_tables() builds the 157 trial unitaries with the registered pulses
(port_pulses of row_02/.../phase_access.py) and weak_pointers(trials, effects, double_at_source, same_link=True)
is the terminal pair reader with the seam unread (coupled/electric_audit.py). The registered menu books ordered
pairs with positive exposures only, so the reflected copy of an ordered pair lies outside it; those 132 words are
built here from the same registered pulses and read by the same registered reader. No function of the other
scripts of this folder enters the computation (result_file.py writes the result); outcome-law.json is read as
data.

Checks
  a  every entry of the 157 x 3 x 3 terminal tables of outcome-law.json equals the registered value (both
     preparations)
  b  both reflected arms from registered values alone, for the two mirrors that admit a code map:
     T(trial)[x][y] against s_x s_y T(reflected trial)[x][y], s = signs of the reflected weak axes. The mirror arm
     reverses every exposure, the same-exposure arm keeps it.
  c  the same-exposure arm of a single turn equals the registered value of the opposite signed turn
Writes registered-reader-check.json beside this file.
"""
import sys

sys.dont_write_bytecode = True
import json
import os
from itertools import permutations
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
from scipy.linalg import block_diag  # noqa: E402

from model.candidate_laws.reciprocal_seam.coupled.electric_audit import operator_state_tables, weak_pointers  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.blind_spectroscopy.phase_access import (  # noqa: E402
    port_pulses,
)
from model.experiments.joined_seam.current_epoch import oriented_cell_frames  # noqa: E402
from result_file import compact, header, write  # noqa: E402

READER = "model/candidate_laws/reciprocal_seam/coupled/electric_audit.py"
PULSES = "model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/blind_spectroscopy/phase_access.py"
FRAMES = "model/experiments/joined_seam/current_epoch.py"
CERT = "model/candidate_laws/reciprocal_seam/coupled/gauge/atomic-rechart.json"
MIRRORS = {"mirror x": ((0, 7, 4, 3, 2, 10, 9, 1, 8, 6, 5, 11), (-1, 1, 1)),
           "mirror y": ((11, 4, 7, 8, 1, 5, 6, 2, 3, 9, 10, 0), (1, -1, 1))}
# control: a proper relabelling that keeps the electric heights (unitary code map, X -> -X, Y -> -Y, Z -> Z)
HALF_TURN = ((11, 2, 1, 8, 7, 10, 9, 4, 3, 6, 5, 0), (-1, -1, 1))
GROUPS = {"idle": [0], "single turns": list(range(1, 25)), "ordered pairs": list(range(25, 157))}

menu = [[]] + [[(p, s)] for p in range(12) for s in (1, -1)] + [[(a, 1), (b, 1)] for a, b in permutations(range(12), 2)]
words = [tuple(word) for word in menu] + [tuple((p, -s) for p, s in word) for word in menu[25:]]
index = {word: i for i, word in enumerate(words)}
_, trials = operator_state_tables()

# the 132 ordered pairs with both exposures reversed, from the registered pulses (as operator_state_tables builds
# the registered trials)
frames = [np.array(frame.evalf(), dtype=float).T for frame in oriented_cell_frames()]
frames = [frame / np.linalg.norm(frame, axis=1)[:, None] for frame in frames]
pulses = {key: block_diag(*blocks) for key, blocks in port_pulses(frames).items()}


def unitary(word):
    out = np.eye(5, dtype=complex)
    for step in word:
        out = pulses[step] @ out
    return out


rebuilt = np.array([unitary(word) for word in words])
assert np.array_equal(rebuilt[:157], trials)             # the same products as the registered trial table
pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
effects = np.array([np.kron(a, b) for a in pauli for b in pauli])
exact = json.loads((HERE / "outcome-law.json").read_text())
assert exact["3_terminal_tables_float"]["menu"] == [[list(e) for e in word] for word in menu]

result = {**header([READER, PULSES, FRAMES, CERT], local=("outcome-law.json",)),
          "a_exact_tables_against_registered_reader": {}, "b_reflected_arms_on_registered_values": {}}
for key, double_at_source in (("DV", True), ("VD", False)):
    registered = weak_pointers(rebuilt, effects, double_at_source, True)           # (289, 3, 3)
    mine = np.array(exact["3_terminal_tables_float"]["tables"][key])
    result["a_exact_tables_against_registered_reader"][key] = {
        "entries": int(mine.size), "largest_absolute_difference": float(np.max(abs(mine - registered[:157])))}
    assert np.max(abs(mine - registered[:157])) < 1e-12
    for name, (g, signs) in MIRRORS.items():
        refl = np.outer(signs, signs)
        entry = {}
        for arm, keep in (("mirror_arm", False), ("same_exposure_arm", True)):
            entry[arm] = {}
            for label, idx in GROUPS.items():
                diffs = [float(np.max(abs(registered[i] - refl * registered[
                    index[tuple((g[p], s if keep else -s) for p, s in words[i])]]))) for i in idx]
                entry[arm][label] = {"trials": len(idx),
                                     "trials_with_a_difference_above_1e-12": int(sum(x > 1e-12 for x in diffs)),
                                     "largest_difference": max(diffs)}
        entry["c_same_exposure_arm_minus_opposite_signed_turn_largest"] = max(
            float(np.max(abs(refl * registered[index[((g[p], s),)]] - registered[index[((p, -s),)]])))
            for p in range(12) for s in (1, -1))
        result["b_reflected_arms_on_registered_values"].setdefault(key, {})[name] = entry
    g0, s0 = HALF_TURN
    result.setdefault("control_proper_half_turn_largest_difference", {})[key] = float(max(
        np.max(abs(registered[i] - np.outer(s0, s0) * registered[index[tuple((g0[p], s) for p, s in words[i])]]))
        for i in range(157)))
    result.setdefault("named_registered_values", {})[key] = {
        "turn of exposure pi/6 at port 1, T[Z][Y]": float(registered[index[((1, 1),)]][2][1]),
        "turn of exposure -pi/6 at port 7, T[Z][Y]": float(registered[index[((7, -1),)]][2][1]),
        "turn of exposure pi/6 at port 7, T[Z][Y]": float(registered[index[((7, 1),)]][2][1])}
write("registered-reader-check.json", result)
print(compact(result))
