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


def test_two_arm_comparison_and_unequal_launch_lanes():
    isolated("""
from runpy import run_path
j = run_path("junction_read.py")
assert j["audit"]() == 12
p, x, y = next(j["geom"]["places"](j["q"]))
data = j["archive"]("junction")
rows = data["trials"][f"{p}/0"]
test = rows["WW/CC"]["flight"]
assert x.w % 2 == 0 and y.c % 2 == 1
assert set(map(int, test["cuts"][0]["entries"])) == {x.w, x.a, x.b}
assert str(y.c) in test["cuts"][1]["entries"]
# The common observer sees the same tie when both arms switch to neutral.
assert rows["WW/WW"]["first"][str(p)] == rows["CC/CC"]["first"][str(p)]
test["cuts"][0], test["cuts"][1] = test["cuts"][1], test["cuts"][0]
try:
    j["flight"](test, j["prepared"](p, x, y), (x.t, p, y.t), data["rosters"][0])
except AssertionError:
    pass
else:
    raise AssertionError("Reversing the paid visits should fail")
""")


def test_single_run_sign_and_missing_report():
    isolated("""
from runpy import run_path
r = run_path("launch_panel.py")
assert r["audit"]() == {0: 1244, 1: 100, 2: 100}
data = r["read"]("transfer/junction_region")
for rows in data["edges"].values():
    issue, other = (row["issue"] for row in rows)
    u, = issue["grants"]
    # Strike just one charged reporter from the otherwise sufficient panel.
    assert u in r["q"]
    partial = {str(v): issue["books"].get(str(v), "") for v in r["q"] if v != u}
    assert r["local_count"](partial) == r["local_count"](other["books"]) == 0
    assert r["local_count"](issue["books"]) != 0
""")


def test_disjoint_panels_and_unknown_turns():
    isolated("""
from runpy import run_path
p = run_path("paired_prefix.py")
lab = p["lab"]
assert lab["audit"]() == {0: 1032, 1: 540, 2: 540}
assert len(p["adjacent"]) == 33
for u, v in p["adjacent"].items():
    assert u != v and len(set(p["near"](u)) | set(p["near"](v))) == 5
# A truncated report must never count as a missed receipt.
u = 33358336
roster = {v: (b"", (p["near"](v), p["near"](v))) for v in p["near"](u)}
assert p["fits"](roster, (u,), (3,))
assert p["fits"](roster, (u,), (4,))
assert p["whole"]()[42, 180, True, True] == 2
""")


def test_return_limited_reserve_and_exterior_prediction():
    isolated("""
from runpy import run_path
r = run_path("reserve.py")
assert sum(r["audit"]().values()) == 3168
readings, matched = r["confirm"]()
assert sum(readings.values()) == 1292 and matched == 12
""")


def test_simultaneous_reserves_and_the_turned_centre():
    isolated("""
from runpy import run_path
p = run_path("patterns.py")
assert p["audit"]() == (243, 187, 33)
""")
