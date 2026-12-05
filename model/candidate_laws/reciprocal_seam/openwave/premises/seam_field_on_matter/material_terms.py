"""The incident seam flux in the registered material operations, for every incident value at once.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/material_terms.py

The script executes the registered repair_terms (strict and quiet repair) and swap_term (booked full exchange)
with a symbol x as incident flux on all 49 ordered stock pairs and records that
  (a) no matter label, collar or amplitude contains x,
  (b) the written flux is x plus the charge that enters the left end.
A polynomial identity in x holds for every incident value. It also records what kind of object the sharp
ElectricField holds: one rational per seam, one per face, blank faces at construction, and a refusal of a term
that belongs to another incoming flux. Writes material-terms.json beside this file.
"""
import inspect
import os
import sys
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

import sympy as sp  # noqa: E402

from model.candidate_laws.reciprocal_seam import electric  # noqa: E402
from model.candidate_laws.reciprocal_seam.electric import (  # noqa: E402
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term,
)
from result_file import LAW, STRICT_WRITE, header, write  # noqa: E402

x = sp.Symbol("x", real=True)
rows = []
strict_pairs = 0
for left in range(7):
    for right in range(7):
        terms = repair_terms(left, right, x)
        swap = swap_term(left, right, x)
        for kind, group in (("repair", terms), ("exchange", (swap,))):
            for t in group:
                free = set()
                for item in (t.left, t.right, t.amplitude, *(t.collar or ())):
                    free |= sp.sympify(item).free_symbols
                assert not free, "a matter label or amplitude depends on the incident flux"
                shift = sp.simplify(t.flux - x)
                assert not shift.free_symbols, "the written shift depends on the incident flux"
                assert t.prior_flux == x
                assert shift == CHARGE_THIRDS[t.left] - CHARGE_THIRDS[left]
                rows.append([kind, left, right, t.left, t.right, str(t.amplitude),
                             list(t.collar) if t.collar else None, int(shift)])
        strict_pairs += len(terms) == 4

# The sharp field object: one rational per seam and one per face.
field = ElectricField([(0, 1), (1, 2), (0, 2)], {(0, 1): F(5, 3)}, faces=[(0, 1, 2)])
kinds = {
    "ElectricField._flux": sorted({type(v).__name__ for v in field._flux.values()}),
    "ElectricField._magnetic": sorted({type(v).__name__ for v in field._magnetic.values()}),
    "entries_per_seam": 1, "entries_per_face": 1,
    "constructor_arguments": str(inspect.signature(ElectricField.__init__)),
    "face_values_start": [str(v) for v in field._magnetic.values()],
}
# A sharp field accepts only the term whose incoming flux it holds.
try:
    field.apply_term(0, 1, repair_terms(6, 0, 0)[0])
    refused = False
except ValueError:
    refused = True
assert refused

out = {
    **header([LAW, STRICT_WRITE]),
    "symbolic_flux_census": {
        "ordered_stock_pairs": 49, "strict_pairs_with_four_terms": strict_pairs,
        "terms_checked": len(rows),
        "matter_amplitude_collar_free_of_incident_flux": True,
        "written_shift_is_constant_in_incident_flux": True,
        "shift_equals_charge_entering_left": True,
    },
    "signatures": {
        "repair_terms": str(inspect.signature(repair_terms)),
        "swap_term": str(inspect.signature(swap_term)),
        "_strict_write": str(inspect.signature(electric._strict_write.__wrapped__)),
        "ElectricField.step": str(inspect.signature(ElectricField.step)),
        "ElectricField.apply_term": str(inspect.signature(ElectricField.apply_term)),
    },
    "sharp_field_object": kinds,
    "sharp_field_refuses_a_term_of_another_incoming_flux": refused,
    "terms_kind_left_right_new_left_new_right_amplitude_collar_shift": rows,
}
write("material-terms.json", out)
print({key: value for key, value in out.items() if not key.startswith("terms")})
