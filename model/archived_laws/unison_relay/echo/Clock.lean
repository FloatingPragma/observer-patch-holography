import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
# Affine clocks for the Relay return

The two transitive journal imports constrain a proposed common time
assignment if each copy is available no earlier than its origin.
Affine clock rates, station placement, the wall ruler and the optical
travel bound remain hypotheses of the interpretation.
-/

namespace UnisonRelay.Echo.Clock

/-- Write 1 at 5 precedes write 4 at 13, and write 61 at 13 precedes
write 64 at 5. The clock offsets cancel even if the imports are delayed. -/
theorem offsets_cancel {a₅ a₁₃ b₅ b₁₃ : ℝ}
    (first : a₅ + b₅ ≤ a₁₃ + 4 * b₁₃)
    (last : a₁₃ + 61 * b₁₃ ≤ a₅ + 64 * b₅) :
    57 * b₁₃ ≤ 63 * b₅ := by
  linarith

theorem clock_ratio {a₅ a₁₃ b₅ b₁₃ : ℝ}
    (h₅ : 0 < b₅) (h₁₃ : 0 < b₁₃)
    (first : a₅ + b₅ ≤ a₁₃ + 4 * b₁₃)
    (last : a₁₃ + 61 * b₁₃ ≤ a₅ + 64 * b₅) :
    0 < b₁₃ / b₅ ∧ b₁₃ / b₅ ≤ 63 / 57 := by
  refine ⟨div_pos h₁₃ h₅, (div_le_iff₀ h₅).2 ?_⟩
  linarith [offsets_cancel first last]

/-- In the chart centred at 13, one origin period is Z wall periods.
P₅ is the proper duration of a period at 5. Reaching a fraction x of
the wall radius in that time requires this speed budget. -/
theorem fraction_budget {x R P₅ M Z : ℝ}
    (hx : 0 ≤ x) (hp : 0 < P₅) (floorR : 28 / 25 * P₅ ≤ R)
    (travel : x * R ≤ M * Z * P₅) :
    x * (28 / 25) ≤ M * Z := by
  apply le_of_mul_le_mul_right _ hp
  rw [mul_assoc]
  exact (mul_le_mul_of_nonneg_left floorR hx).trans travel

/-- If 5 is on the wall then the effective speed cap M, normalized to
the wall, must reach 76/75. -/
theorem wall_peak {R P₅ M Z : ℝ}
    (hp : 0 < P₅) (floorR : 28 / 25 * P₅ ≤ R)
    (hz : 0 < Z) (ratio : Z ≤ 63 / 57) (travel : R ≤ M * Z * P₅) :
    76 / 75 ≤ M ∧ 1 < M := by
  have cost := fraction_budget zero_le_one hp floorR (by rwa [one_mul])
    (M := M) (Z := Z)
  have lower : 76 / 75 ≤ M := by
    apply le_of_mul_le_mul_right _ hz
    linarith
  exact ⟨lower, by linarith⟩

/-- At most 75/76 of the radius is reachable under a unit cap. -/
theorem unit_fraction {x R P₅ M Z : ℝ}
    (hx : 0 ≤ x) (hp : 0 < P₅) (floorR : 28 / 25 * P₅ ≤ R)
    (hz : 0 < Z) (ratio : Z ≤ 63 / 57)
    (travel : x * R ≤ M * Z * P₅) (unit : M ≤ 1) :
    x ≤ 75 / 76 := by
  have cost := fraction_budget hx hp floorR travel
  linarith [mul_le_mul_of_nonneg_right unit hz.le]

/-- In wall periods, suppose both imports and both legs of the return
share a lower bound D on one-way travel time. The two-period return
then gives D ≤ Z. Journal precedence alone does not give this premise. -/
theorem common_cone {a₅ a₁₃ Z D : ℝ}
    (first : a₅ + 1 + D ≤ a₁₃ + 4 * Z)
    (last : a₁₃ + 61 * Z + D ≤ a₅ + 64) (echo : D ≤ Z) :
    D ≤ 63 / 59 ∧ (∀ M : ℝ, 0 ≤ M → 28 / 25 ≤ M * D → 236 / 225 ≤ M) := by
  have bound : D ≤ 63 / 59 := by linarith
  refine ⟨bound, ?_⟩
  intro M hm travel
  linarith [mul_le_mul_of_nonneg_left bound hm]

/-- If the two proper periods agree, the centre lapse N relative to
the wall obeys Z * N = 1. The return constrains the cap relative to N. -/
theorem equal_periods {Z N M : ℝ}
    (hn : 0 < N) (periods : Z * N = 1) (travel : 28 / 25 ≤ M * Z) :
    28 / 25 * N ≤ M := by
  have h := mul_le_mul_of_nonneg_right travel hn.le
  rwa [mul_assoc, periods, mul_one] at h

assert_no_sorry offsets_cancel
assert_no_sorry clock_ratio
assert_no_sorry fraction_budget
assert_no_sorry wall_peak
assert_no_sorry unit_fraction
assert_no_sorry common_cone
assert_no_sorry equal_periods

end UnisonRelay.Echo.Clock
