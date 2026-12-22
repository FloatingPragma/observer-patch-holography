import Mathlib
import Mathlib.Util.AssertNoSorry

namespace MamenasVisser.RepairStop

/-- If an uncut parent either splits all its edges or none, agreeing on
each shared midpoint forces one decision throughout a connected mesh. -/
theorem uniform_split {V : Type*} (edge : V → V → Prop)
    (conn : ∀ a b, Relation.ReflTransGen edge a b)
    (split : V → Bool) (matchEdge : ∀ a b, edge a b → split a = split b)
    (a b : V) : split a = split b := by
  induction conn a b with
  | refl => rfl
  | tail _ h ih => exact ih.trans (matchEdge _ _ h)

/-- Any realized request forces the admissible common split everywhere. -/
theorem one_request_forces_all {V : Type*} (edge : V → V → Prop)
    (conn : ∀ a b, Relation.ReflTransGen edge a b)
    (ask split : V → Bool) (matchEdge : ∀ a b, edge a b → split a = split b)
    (honor : ∀ v, ask v = true → split v = true) (request : ∃ a, ask a = true)
    (v : V) : split v = true := by
  obtain ⟨a, h⟩ := request
  exact (uniform_split edge conn split matchEdge v a).trans (honor a h)

/-- Each split removes one triangle and supplies four. A proper partial
shell has neither permitted whole-sphere count. -/
theorem mixed_shell_size (cells n : ℕ) (lo : 0 < n) (hi : n < cells) :
    cells < cells + 3*n ∧ cells + 3*n < 4*cells := by omega

/-- Three independent incident edge flags and two neighboring triangles
sharing one edge give the exact request and disagreement probabilities. -/
theorem four_visit_counts :
    1 - (17/32 : ℚ)^3 = 27855/32768 ∧
    2*(17/32 : ℚ)^3*(1-(17/32 : ℚ)^2) = 3611055/16777216 := by
  constructor <;> norm_num

assert_no_sorry uniform_split
assert_no_sorry one_request_forces_all
assert_no_sorry mixed_shell_size
assert_no_sorry four_visit_counts
end MamenasVisser.RepairStop
