import Lean.Elab.Tactic.Omega

/-! Finite character counts for left Weyl fields in the standard global group.
Here indices, anomaly coefficients and character signs are calibrated inputs.
See README.md for the representation-theoretic reduction and charge lifts. -/

namespace OPH.LevelIndexedRepair.HyperchargeTurn

/-- f,a count all 3,bar3, and s,o count both orientations of sextets and
octets, all weighted by their weak dimensions. Twice the colour index
bounds the absolute signed character. -/
theorem no_large_colour (f a s o : Nat) (d : Int)
    (budget : f + a + 5*s + 6*o < 13)
    (bound : d ≤ 3*(f : Int) + 3*a + 6*s) (reading : 27 < d) :
    s = 0 ∧ o = 0 := by
  omega

/-- After eliminating larger irreps, e and b count the pairs of weak
components in even-dimensional fundamental and antifundamental multiplets.
The remaining components have odd weak dimension. Positive orientation. -/
theorem character_saturation (e b oddF oddA : Nat) (d : Int)
    (budget : 2*e + oddF + 2*b + oddA < 13)
    (colourAnomaly : 2*e + oddF = 2*b + oddA)
    (traceValue : d = 3*(2*(e : Int) + oddA - oddF - 2*b))
    (reading : 27 < d) :
    d = 36 ∧ e = 3 ∧ oddF = 0 ∧ b = 0 ∧ oddA = 6 := by
  omega

/-- Once three triplet doublets and only weak-singlet coloured additions
remain, a nonzero bin-2 yield selects the six antifundamentals. Bin 2
can contain a residual antitriplet or sextet. -/
theorem bin_two (f a s b o : Nat) (budget : f + a + 5*s + 5*b + 6*o < 7)
    (colourAnomaly : 6 + f + 7*s = a + 7*b) (bin : a + s > 0) :
    f = 0 ∧ a = 6 ∧ s = 0 ∧ b = 0 ∧ o = 0 := by
  have hs : s = 0 ∨ s = 1 := by omega
  have hb : b = 0 ∨ b = 1 := by omega
  rcases hs with rfl | rfl <;> rcases hb with rfl | rfl <;> omega

end OPH.LevelIndexedRepair.HyperchargeTurn
