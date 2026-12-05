"""The sign of a quadratic word phase against the coupling theorem, and the variable a transport reads as a phase.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/action_sign.py

Part 1. Sign. The delayed crossing on one face-free seam, symbolic in the incident seam value E (registered
orientation: outward divergence equals charge, specification "Electric seams") and the charge q. Exponent of
"cross one step later" minus exponent of "cross at once" for
  a. the field part of the declared step Lagrangian used as a word phase, exp(+i (h/2) E^2) per step;
  b. the source part of the declared coupled action (Lean PortChargeMinimalCoupling.interactionA:
     h <J_n, A_(n+1)>, J_n = -(q/h) on a forward hop), transcribed to the registered orientation. The Lean
     Gauss constraint is "net inflow of E equals charge" (realBoundary E = rho), so E_Lean = -E_registered; the
     transcription is checked below against the Lean Ampere update E_(n+1) - E_n = -h J_n;
  c. the full declared coupled action evaluated on the registered words, a + b;
  d. the electric term of a lattice gauge theory in the electric basis, exp(-i (h/2) E^2) per step.
Lean theorem TransportedChargeForceLaw.exchange_action_difference: q h E_Lean at the step of the delayed
crossing, potentials held fixed.

Part 2. The variable that a transport reads as a phase. S prepares N circulation words of the face (0, 1, 7) of
the cell with a phase step theta between neighbours, a commissioned preparation. P carries a -e single once
around the face against parking, with every seam unread and no face step. Closed form of the matter reader:
(1 + (1 - 1/N) cos theta) / 2.

The script reads no file. The digests in its result bind the transcription to the Lean modules it follows.
Writes action-sign.json beside this file.
"""
import cmath
import math
import os
import sys
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

import sympy as sp  # noqa: E402

from result_file import header, write  # noqa: E402

TRANSCRIBED = ["Lean/Geometry/PortChargeMinimalCoupling.lean", "Lean/Geometry/TransportedChargeForceLaw.lean",
               "Lean/Screen/ScaledMaxwellStability.lean"]
out = header(TRANSCRIBED)

# ---------------------------------------------------------------- Part 1
E, q, h, a0 = sp.symbols("E q h a0", real=True)


def history(hop_step):
    """Registered seam values during the three half steps n = -1, 0, 1, with a forward hop of
    charge q after half step `hop_step` (registered rule: the seam value drops by q)."""
    values = []
    value = E
    for n in (-1, 0, 1):
        values.append(value)
        if n == hop_step:
            value = value - q
    return values                                   # registered E at n = -1, 0, 1


def parts(hop_step):
    reg = history(hop_step)
    lean_E = [-x for x in reg]                       # E_Lean = -E_registered
    J = [(-(q / h) if n == hop_step else 0) for n in (-1, 0, 1)]
    # Lean Ampere update without faces: E_(n+1) - E_n = -h J_n
    assert sp.simplify(lean_E[1] - lean_E[0] + h * J[0]) == 0 and sp.simplify(lean_E[2] - lean_E[1] + h * J[1]) == 0
    A = [a0]                                         # Lean potential, A_(n+1) = A_n - h E_n
    for x in lean_E:
        A.append(A[-1] - h * x)
    field = sum(h / 2 * x ** 2 for x in lean_E)      # (h/2) |E_n|^2, same in both orientations
    source = sum(h * J[i] * A[i + 1] for i in range(3))
    energy = -field                                  # exponent of exp(-i h H_E), H_E = E^2 / 2
    return field, source, energy


prompt, delayed = parts(-1), parts(0)
diff = [sp.expand(d - p) for d, p in zip(delayed, prompt)]
theorem = sp.expand(q * h * (-E))                    # q h E_Lean with E_Lean = -E at the delayed step
out["1_delayed_minus_prompt_exponent_on_one_face_free_seam"] = {
    "a_field_part_of_the_declared_action_as_word_phase_at_g_plus_1": str(diff[0]),
    "b_source_part_of_the_declared_coupled_action": str(diff[1]),
    "c_full_declared_coupled_action_on_the_registered_words": str(sp.expand(diff[0] + diff[1])),
    "d_electric_term_of_a_lattice_gauge_theory": str(diff[2]),
    "exchange_action_difference_in_registered_orientation": str(theorem),
    "b_equals_the_theorem": sp.simplify(diff[1] - theorem) == 0,
    "value_dependent_part_of_a_is_minus_the_theorem": sp.simplify(sp.diff(diff[0], E) + sp.diff(theorem, E)) == 0,
    "value_dependent_part_of_d_equals_the_theorem": sp.simplify(sp.diff(diff[2], E) - sp.diff(theorem, E)) == 0,
    "c_has_no_value_dependence": sp.diff(sp.expand(diff[0] + diff[1]), E) == 0,
    "at_q_minus_3_h_one_third": {
        "a": str(diff[0].subs({q: -3, h: sp.Rational(1, 3)})), "b_and_theorem": str(diff[1].subs({q: -3, h: sp.Rational(1, 3)})),
        "d": str(diff[2].subs({q: -3, h: sp.Rational(1, 3)})),
        "theorem_at_seam_values_3_0_minus_3": [str(theorem.subs({q: -3, h: sp.Rational(1, 3), E: v})) for v in (3, 0, -3)],
    },
}

# ---------------------------------------------------------------- Part 2
# On the face (0, 1, 7) one trip of the -e single adds one unit of circulation to the seam word.
# Sector n = number of circulation units. No other register changes, so sectors label the terms.
theta = math.pi / 3
rows = {}
for N in (1, 2, 3, 8, 64):
    amp = {}
    for n in range(N):                               # S's preparation: N sectors, phase step theta
        for c in (0, 1):                             # P: parked or carried once around
            amp[(c, n + c)] = cmath.exp(1j * theta * n) / math.sqrt(2 * N)
    bright = quad = 0.0
    for sector in range(N + 1):
        a = amp.get((0, sector), 0)
        b = amp.get((1, sector), 0)
        bright += abs(a + b) ** 2 / 2
        quad += abs(a + 1j * b) ** 2 / 2
    rows[str(N)] = {"bright": round(bright, 12), "closed_form": round((1 + (1 - 1 / N) * math.cos(theta)) / 2, 12),
                    "quadrature": round(quad, 12), "closed_form_quadrature": round((1 + (1 - 1 / N) * math.sin(theta)) / 2, 12)}
    assert abs(bright - (1 + (1 - 1 / N) * math.cos(theta)) / 2) < 1e-12
out["2_matter_reader_against_number_of_circulation_sectors_theta_pi_over_3"] = rows

print(write("action-sign.json", out), end="")
