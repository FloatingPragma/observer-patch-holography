import Mathlib.Tactic

namespace OPH.MamenasVisser.IndividualOutlet

/-- With one recorded occupation, disjoint passive receivers cannot
both record a complete occupation. -/
theorem one_occupation_excludes_two (near far residue : ℕ)
    (total : near + far + residue = 1) : ¬ (1 ≤ near ∧ 1 ≤ far) := by
  omega

/-- Resolved signed charges can distinguish two readings with the
same aggregate charge. -/
theorem neutral_pair_needs_subread (a b : ℝ)
    (paired : a + b = 0) (nonzero : a ≠ 0) :
    0 < a^2 + b^2 := by
  have vanish : b = -a := by linarith
  rw [vanish]
  nlinarith [sq_pos_of_ne_zero nonzero]

/-- Any measured terminal energy plus independently retained residue
equals the source debit in the matched finite calorimeter. -/
theorem residual_is_measured (e left right rem : ℝ)
    (balance : e = left + right + rem) : e - (left + right) = rem := by
  linarith

end OPH.MamenasVisser.IndividualOutlet
