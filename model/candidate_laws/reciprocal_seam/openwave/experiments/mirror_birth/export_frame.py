"""Write the registered port frames as data for the second method (second_method.mjs): frame.json.

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/mirror_birth/export_frame.py

Each coordinate is a pair [a, b] of rationals for a + b sqrt5, from oriented_cell_frames() of
model/experiments/joined_seam/current_epoch.py; the 30 cell seams are those of executable_model/carrier.py.
"""
import sys

sys.dont_write_bytecode = True
import json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402
import sympy as sp  # noqa: E402


def pair(x):
    poly = sp.Poly(sp.expand(x), C.S5) if sp.expand(x).has(C.S5) else None
    a = sp.Rational(sp.expand(x)) if poly is None else sp.Rational(poly.coeff_monomial(1))
    b = sp.Rational(0) if poly is None else sp.Rational(poly.coeff_monomial(C.S5))
    assert sp.expand(a + b * C.S5 - x) == 0
    return [str(a), str(b)]


out = {**C.header([C.FRAMES, C.CARRIER]),
       "seams": [list(e) for e in C.CELL_SEAMS],
       "slow_frame_v": [[pair(C.V_SYM[i, p]) for i in range(3)] for p in range(12)],
       "conjugate_frame_w": [[pair(C.W_SYM[i, p]) for i in range(3)] for p in range(12)]}
C.write("frame.json", out)
print(json.dumps(out["slow_frame_v"][:3]), "...")
