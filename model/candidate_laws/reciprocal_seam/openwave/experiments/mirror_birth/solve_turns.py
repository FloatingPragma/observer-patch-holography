"""Finite turns at the contact angle, all 60 orientation-reversing relabellings of the twelve ports.

From the RER root (about two minutes):

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/mirror_birth/solve_turns.py

Direct exact solve in Q(s, sqrt3, i) of
    linear      X pulse(p, pi/6)       = pulse(g(p), pi/6) X   for all ports p
    antilinear  X conj(pulse(p, pi/6)) = pulse(g(p), pi/6) X   for all ports p
with the function part_e of solve_maps.py. Both systems ask for the turn of the same exposure at the relabelled
port. A turn of exposure t has the three distinct eigenvalues e^{it}, e^{-it}, 1 for 0 < t < pi, so its spectral
projectors P_p, Q_p are polynomials in it. A linear X then intertwines P and Q separately (the generator system);
an antilinear X K has to send the colour projector conj(P_p) to the weak projector Q_g(p), which forces X = 0.
The solve confirms both. The antilinear code map of a reflection takes the turn of exposure t at p to the turn
of exposure -t at g(p); outcome_law.py checks that at all twelve ports. The solution spaces are diagnostics of the
computation. Writes solve-turns.json beside this file.
"""
import sys

sys.dont_write_bytecode = True
import json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402
import solve_maps as S  # noqa: E402

improper = [(str(list(g)), g) for g in C.PORT_MAPS if C.frame_matrix(g)[2] == -1]
rows = S.part_e(improper, ("pi/6",))
counts = {}
for r in rows:
    key = f"linear dim {r['linear_solution_dim']}, antilinear dim {r['antilinear_solution_dim']}"
    counts[key] = counts.get(key, 0) + 1
result = {**C.header([C.CARRIER, C.FRAMES, C.PULSE_SOURCE, C.SPEC], local=("solve_maps.py",)),
          "exposure_at_p_and_at_g(p)": "pi/6", "improper_maps": len(improper), "solution_spaces": counts,
          "rows": {"columns": ["map", "linear dim", "antilinear dim"],
                   "rows": [[json.loads(r["map"]), r["linear_solution_dim"], r["antilinear_solution_dim"]]
                            for r in rows]}}
C.write("solve-turns.json", result)
print(C.compact({k: v for k, v in result.items() if k != "rows"}))
