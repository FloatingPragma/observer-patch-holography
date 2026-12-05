"""Three records on the one-cell preparation of the interference test.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/cell_ledger.py

(a) Energy ledger of the strict write. The registered strict write on seam 0-1 at the three settings of S: the
    matter records of its four terms are identical, while the half-sum of squared seam readings of the chart
    changes by a different amount at each setting (change = shift * incident reading + shift^2 / 2).
(b) The bookkeeping of alternatives.py reproduces the registered row 5 replay: the held seam 7-10 reads
    -1/81 e for "charge at port 1" minus "charge at port 0" after two waits.
(c) The seam words that S installs are the words that the registered booked round trips of one unit around
    the face leave (row 5: loop 1-0-7-1 and its reverse), started from the heralded charge at port 1.
Writes cell-ledger.json beside this file.
"""
import os
import sys
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

from alternatives import (  # noqa: E402
    DOUBLE, H, VACANT, WEAK_UP, Limb, cell_chart, clone, op_repair, op_step, op_swap, start, sub, word,
)
from result_file import CARRIER, LAW, STRICT_WRITE, header, write  # noqa: E402

cell = cell_chart()
face = (0, 1, 7)
out = {**header([LAW, STRICT_WRITE, CARRIER]), "a_strict_write_ledger": {}}
reference = None
for name, k in (("forward", 1), ("blank", 0), ("reverse", -1)):
    w = {(0, 5): -3}
    for e, v in cell.loop_word(face, 3 * k).items():
        w[e] = w.get(e, 0) + v
    field = cell.field(w)
    field.step(H)
    stocks = dict.fromkeys(cell.ports, WEAK_UP)
    stocks[0], stocks[1] = DOUBLE, VACANT
    before = sum(x * x for x in word(cell, field)[0]) / 2
    seam = field.read(0, 1)
    state = op_repair(start(cell, stocks, clone(field)), 0, 1)
    matter = [(str(L.amp), L.matter()) for L in state]
    if reference is None:
        reference = matter
    assert matter == reference
    changes = []
    for L in state:
        after = sum(x * x for x in word(cell, L.field)[0]) / 2
        shift = L.field.read(0, 1) - seam
        assert after - before == shift * seam + F(shift * shift, 2)
        changes.append({"stocks_at_0_1": [L.stocks[0], L.stocks[1]], "collar": list(L.collars[0][1]),
                        "written_shift_thirds": str(shift),
                        "change_of_half_sum_of_squared_seam_readings": str(after - before)})
    out["a_strict_write_ledger"][name] = {"seam_0_1_reading_before_thirds": str(seam), "terms": changes}
out["a_strict_write_ledger"]["matter_records_identical_in_all_three_settings"] = True
out["a_strict_write_ledger"]["rule"] = "change = shift * incident reading + shift^2 / 2, in (e/3)^2"

# (b) The bookkeeping of alternatives.py against the registered row 5 replay (its table, step 3): the held
# seam 7-10 reads -1/81 e for "charge at port 1" minus "charge at port 0".
field = cell.field({(0, 5): -3})
field.step(H)
stocks = dict.fromkeys(cell.ports, WEAK_UP)
stocks[0], stocks[1] = DOUBLE, VACANT
state = op_step(op_repair(start(cell, stocks, field), 0, 1), 2)
at_home = next(L for L in state if L.stocks[1] == 5)
at_donor = next(L for L in state if L.stocks[0] == 5)
contrast = F(at_home.field.read(7, 10) - at_donor.field.read(7, 10), 3)
assert contrast == F(-1, 81)
out["b_bookkeeping_against_registered_row05_replay"] = {
    "held_seam": [7, 10], "contrast_in_e_after_two_waits": str(contrast), "registered_value": "-1/81"}

# (c) The seam words that S installs are the words left by the registered booked round trips of one unit
# around the face, started from the heralded charge at port 1.
herald = [L for L in op_repair(start(cell, stocks, cell.field({(0, 5): -3})), 0, 1) if L.stocks[1] == 5][:1]
parked = word(cell, herald[0].field)
trips = {}
for name, route in (("row 5 forward loop 1-0-7-1", (1, 0, 7, 1)), ("row 5 reverse loop 1-7-0-1", (1, 7, 0, 1))):
    state = [Limb(herald[0].amp, dict(herald[0].stocks), herald[0].collars, clone(herald[0].field))]
    for x, y in zip(route, route[1:]):
        state = op_swap(state, x, y)
    assert state[0].stocks == herald[0].stocks
    left = sub(word(cell, state[0].field), parked)
    for k in (1, -1):
        target = tuple(cell.loop_word(face, 3 * k).get(e, 0) for e in cell.edges)
        if left[0] == target:
            trips[name] = "forward (k = +1)" if k == 1 else "reverse (k = -1)"
    assert name in trips and not any(left[1])
out["c_settings_of_S_as_registered_round_trips"] = trips
print(write("cell-ledger.json", out), end="")
