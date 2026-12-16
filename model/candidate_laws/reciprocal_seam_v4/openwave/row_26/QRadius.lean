import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A necessary condition on distances and action transfer for any proposed
vacuum ball with a 1-Lipschitz modular weight. Input x is the weighted
difference from the sender, including the action transfer. -/

namespace ReciprocalSeam.QRadius
open Real
noncomputable section

variable {ι : Type} [Fintype ι]

/-- Complete a square on every neighbour. The distance bound can also
come from a coupling of two distributed source profiles. -/
theorem budget (v m x d : ι → ℝ) (t : ℝ)
    (pos : ∀ i, 0 < v i) (lip : ∀ i, x i ^ 2 ≤ d i ^ 2) :
    2 * t * (∑ i, m i * x i) ≤
    (∑ i, v i * d i ^ 2) + t ^ 2 * (∑ i, m i ^ 2 / v i) := by
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum ?_
  intro i _
  have h := pos i
  have a := mul_le_mul_of_nonneg_left (lip i) h.le
  have b := div_nonneg (sq_nonneg (v i * x i - t * m i)) h.le
  have idn : (v i * x i - t * m i)^2 / v i =
      v i * x i^2 - 2*t*(m i*x i) + t^2*(m i^2 / v i) := by
    field_simp
    ring
  rw [idn] at b
  linarith only [a,b]

/-- The measured first slope, with the proposed conformal energy and
pilot budget, requires a distance cost above 30.5 on every radius. -/
theorem necessary (v m x d : ι → ℝ)
    (pos : ∀ i, 0 < v i) (lip : ∀ i, x i ^ 2 ≤ d i ^ 2)
    (pilots : ∑ i, m i ^ 2 / v i = 30528)
    (first : 2 * π * (∑ i, m i * x i) = 8748 * log 2) :
    30.5 < ∑ i, v i * d i ^ 2 := by
  have low : 965.06 < ∑ i, m i * x i := by
    apply lt_of_mul_lt_mul_left _ (show 0 ≤ 2 * π by positivity)
    rw [first]
    linarith only [Real.pi_lt_d20, Real.log_two_gt_d9]
  have b := budget v m x d (965.06 / 30528) pos lip
  rw [pilots] at b
  linarith only [low,b]

assert_no_sorry budget
assert_no_sorry necessary

end
end ReciprocalSeam.QRadius
