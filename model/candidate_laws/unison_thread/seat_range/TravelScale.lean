import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A single calibrated time bin contributes a nonnegative three-point difference.
Here S is the sum of its four conditional probabilities. The signed difference
between the first and last entries, divided by S, is x. Omit zero bins.
-/

namespace Thread.TravelScale

noncomputable def part (S x t : ℝ) := S * x^2 / 2 * (1-t^2) / (1+t*x)

noncomputable def gap (S x : ℝ) :=
  part S x 0 - (part S x (-1/2) + part S x (1/2))/2

theorem identity (S x : ℝ) (hx : x^2 ≤ 1) :
    gap S x = S*x^2*(1-x^2)/(2*(4-x^2)) := by
  have h₁ : 0 < 2 - x := by nlinarith [sq_nonneg (x-1)]
  have h₂ : 0 < 2 + x := by nlinarith [sq_nonneg (x+1)]
  have h₃ : 0 < 4 - x^2 := by linarith
  unfold gap part
  field_simp
  ring_nf
  field_simp
  ring

theorem nonneg (S x : ℝ) (hs : 0 < S) (hx : x^2 ≤ 1) :
    0 ≤ gap S x := by
  rw [identity S x hx]
  exact div_nonneg (mul_nonneg (mul_nonneg hs.le (sq_nonneg x))
    (by linarith)) (by linarith)

theorem strict (S x : ℝ) (hs : 0 < S) (hx : 0 < x^2) (hm : x^2 < 1) :
    0 < gap S x := by
  rw [identity S x hm.le]
  exact div_pos (mul_pos (mul_pos hs hx) (by linarith)) (by linarith)

/-- A single mixed bin obstructs a common scale even if the remaining
bins are allowed any nonnegative total gap. -/
theorem no_scale (S x rest scale : ℝ)
    (hs : 0 < S) (hx : 0 < x^2) (hm : x^2 < 1)
    (hr : 0 ≤ rest) :
    gap S x + rest ≠ scale - (scale + scale)/2 := by
  linarith [strict S x hs hx hm]

assert_no_sorry identity
assert_no_sorry nonneg
assert_no_sorry strict
assert_no_sorry no_scale

end Thread.TravelScale
