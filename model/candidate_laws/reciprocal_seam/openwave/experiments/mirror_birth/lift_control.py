"""Control of the exact step: for the 60 proper relabellings the solver of solve_maps.py must return the
registered lifts.

From the RER root (under a minute):

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/mirror_birth/lift_control.py

The 120 exact signed lifts come from the record premises/spin_and_exchange/lifts.py (products of the registered
vertex turns along the words of coupled/gauge/atomic-rechart.json). For every lift L of a proper map g the script
checks, in exact arithmetic over Q(sqrt5, i), that
  a  L solves the linear system of solve_maps.py (L A_p = A_g(p) L and L B_p = B_g(p) L for all ports),
  b  the solver's two-dimensional solution space for g is {c1 colour(L) (+) c2 weak(L)},
  c  L commutes with the code charge reader exactly when the solver reports a unitary map with the charge reader.
Writes lift-control.json beside this file.
"""
import sys

sys.dont_write_bytecode = True
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402
import solve_maps as S  # noqa: E402
import sympy as sp  # noqa: E402

LIFTS = "model/candidate_laws/reciprocal_seam/openwave/premises/spin_and_exchange/lifts.py"
CERT = "model/candidate_laws/reciprocal_seam/coupled/gauge/atomic-rechart.json"
sys.path.insert(0, str(C.ROOT / Path(LIFTS).parent))
from lifts import lifts  # noqa: E402

_, _, _, registered = lifts()
zero = sp.zeros(5)
solve, keep, spans, with_charge = 0, [], 0, {}
for entry in registered:
    g = tuple(entry["map"])
    L = sp.diag(entry["colour"], entry["weak"])
    assert C.frame_matrix(g)[2] == 1
    for p in range(12):
        for (A, B) in zip(S.PAIRS[p], S.PAIRS[g[p]]):
            assert (L * A - B * L).applyfunc(sp.expand) == zero
    solve += 1
    if (L * S.QC - S.QC * L).applyfunc(sp.expand) == zero:
        keep.append(list(g))
    if g not in with_charge:
        basis = S.solution_space(g, False)
        assert len(basis) == 2
        for X in basis:                                  # every solution is c1 colour(L) (+) c2 weak(L)
            for part, ref in ((X[:3, :3], entry["colour"]), (X[3:, 3:], entry["weak"])):
                ratio = next((a / b for a, b in zip(part, ref) if b != 0), 0)
                assert (part - ratio * ref).applyfunc(sp.radsimp).applyfunc(sp.expand) == sp.zeros(*part.shape)
            assert X[:3, 3:] == sp.zeros(3, 2) and X[3:, :3] == sp.zeros(2, 3)
        spans += 1
        with_charge[g] = S.has_invertible(S.solution_space(g, False, True))
charge_maps = sorted(list(g) for g, ok in with_charge.items() if ok)
assert sorted(map(tuple, {tuple(k) for k in keep})) == sorted(map(tuple, charge_maps))
result = {**C.header([LIFTS, CERT, C.FRAMES, C.CARRIER], local=("solve_maps.py",)),
          "registered_lifts": len(registered), "lifts_that_solve_the_linear_system": solve,
          "proper_maps_whose_solution_space_is_spanned_by_the_blocks_of_the_registered_lift": spans,
          "lifts_that_commute_with_the_code_charge_reader": len(keep),
          "their_port_maps": charge_maps,
          "solver_reports_a_unitary_map_with_the_charge_reader_for_exactly_these_maps": True}
C.write("lift-control.json", result)
print(C.compact({k: v for k, v in result.items() if k != "inputs_sha256"}))
