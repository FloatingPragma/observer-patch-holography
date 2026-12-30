"""Known laboratory interventions, never arguments to the count decoder."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "rig.py"))
P, Y, B = R["P"], R["Y"], R["PAIRS"][1][0]
# Payment where free service stops, retirement at the stop, and fresh inputs.
CASES = {
    "empty": (7, True, {}),
    "at P": (8, False, {}),
    "at Y": (9, False, {}),
    "onward": (10, False, {}),
    "remove P": (8, True, {}),
    "remove Y": (9, True, {}),
    "replace Y": (9, True, {Y: 1}),
    "217": (8, False, {P: 216}),
    "577": (9, False, {Y: 576}),
    "mixture": (7, True, {P: 23, Y: 17}),
    "three": (7, True, {P: 3}),
    "other": (7, True, {B: 1, Y: 1}),
}
