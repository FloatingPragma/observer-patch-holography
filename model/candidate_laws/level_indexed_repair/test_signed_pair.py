"""Check the launch, the failed vote, positive receipts and the finite bounds."""

from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).parent / "experiments/particle_identification/charge/transfer"


def isolated(source):
    # The historical calibration readers import sibling scripts by basename.
    subprocess.run([sys.executable, "-IBS", "-c", source], cwd=HERE, check=True)


def test_comparison_and_held_apparatus():
    isolated("""
from runpy import run_path
p = run_path("pair_probe.py", run_name="__main__")
arc = (20, 30, 40, 50, 60, 70, 80)
roster = {"30": [[], [40]], "70": [[], [60, 90]]}
assert p["read"]({"30": "03"}, {}, roster, arc, 1, 90) is None
assert p["read"]({"30": "03"}, {"70": "0403"}, roster, arc, 1, 90) == "neutral"
held = p["archive"]("mirror")
trial = next(iter(held["trials"].values()))["ready"]
trial["neutral"]["reply"] = trial["split"]["reply"]
try:
    p["return_audit"](held)
except AssertionError:
    pass
else:
    raise AssertionError("A substituted report passed the positive receipt test")
""")


def test_outside_agreement_requires_the_measured_order():
    isolated("""
from runpy import run_path
p = run_path("pair_bounds.py")
assert sum(p["polarities"]().values()) == 510
table = p["chart"]()
assert p["returns"](table) == 40320
try:
    p["returns"]({**table, "C": "*WF"})
except AssertionError:
    pass
else:
    raise AssertionError("The reversed turn at C passed the comparison")
""")
