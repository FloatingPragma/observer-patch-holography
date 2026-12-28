import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.InterfaceBalance

/-- On each realization the two disjoint interiors exhaust their physical
union up to their zero-volume common face. Fixing both volumes fixes the union. -/
theorem fixed_union_volume {a b u a' b' u' : ℝ}
    (before : u = a + b) (after : u' = a' + b') (ha : a' = a) (hb : b' = b) :
    u' = u := by linarith

/-- The mismatch in the union first law when the two smaller first laws
are subtracted. Variables h, a and v denote first variations. Mutual
information is H_A+H_B-H_U. Each p multiplies its own volume differential. -/
theorem interface_residual {hA hB hU i aA aB aU seam vA vB vU η pA pB pU : ℝ}
    (joint : i = hA + hB - hU) (area : aU = aA + aB - 2 * seam)
    (volume : vU = vA + vB) :
    i + 2 * η * seam - (pA-pU)*vA - (pB-pU)*vB =
      (hA + η*aA - pA*vA) + (hB + η*aB - pB*vB) - (hU + η*aU - pU*vU) := by
  rw [joint, area, volume]
  ring

/-- All three measured balance tolerances propagate to the single face. -/
theorem interface_error {res rA rB rU eA eB eU : ℝ}
    (glued : res = rA + rB - rU)
    (A : |rA| ≤ eA) (B : |rB| ≤ eB) (U : |rU| ≤ eU) :
    |res| ≤ eA + eB + eU := by
  rw [abs_le] at A B U ⊢
  constructor <;> linarith

/-- A blind area reader and a common volume multiplier require
the observed information slope to fit in the combined error budget. -/
theorem blind_common_multiplier {i η seam vA vB pA pB pU e : ℝ}
    (bound : |i + 2 * η * seam - (pA-pU)*vA - (pB-pU)*vB| ≤ e)
    (blind : seam = 0) (first : pA = pU) (second : pB = pU) :
    |i| ≤ e := by simpa [first, second, blind] using bound

#print axioms fixed_union_volume
#print axioms interface_residual
#print axioms interface_error
#print axioms blind_common_multiplier

end OPH.InterfaceBalance
