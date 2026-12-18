import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.Ring.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! Implications of two signed angular responses. Readouts, error bounds
and the identification with solid harmonics are separate inputs. -/
namespace Loom.Moments

/-- In a single degree, the test annihilates the reference mixture
and has nonnegative response to equal radii. The alternative is
farther out on the same side of the reference. -/
theorem response {u v k r g : ℝ}
    (zero : u + k*v = 0) (toward : 0 ≤ u+v)
    (side : (r ≤ k ∧ k < 1) ∨ (k ≤ r ∧ 1 < k))
    (gain : 0 ≤ g) : g*(u+r*v) ≤ 0 := by
  apply mul_nonpos_of_nonneg_of_nonpos gain
  rcases side with ⟨h, h'⟩ | ⟨h, h'⟩
  · have t : 0 ≤ v := by
      by_contra! hv
      nlinarith [mul_neg_of_pos_of_neg (sub_pos.mpr h') hv]
    nlinarith [mul_nonneg (sub_nonneg.mpr h) t]
  · have t : v ≤ 0 := by
      by_contra! hv
      nlinarith [mul_pos (sub_pos.mpr h') hv]
    nlinarith [mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr h) t]

/-- Shared calibration can absorb a common change of both radii.
Here b denotes the common scale raised to the tested degree. -/
theorem invisible {a b u v x y : ℝ} (h : b ≠ 0) :
    (a/b)*(b*x*u+b*y*v) = a*(x*u+y*v) := by
  rw [show b*x*u+b*y*v = b*(x*u+y*v) by ring, ← mul_assoc, div_mul_cancel₀ _ h]

/-- Even if the two positive comparisons are at different labels,
a sufficiently rapid monotone relative expansion is impossible. -/
theorem factor {x y f : ℝ} (early : 1/2 < x) (late : y < 2)
    (growth : f*x ≤ y) : f < 4 := by
  by_contra! h
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ x by linarith)]

/-- For each early sample and each late one the relative change of the
high-degree response is at least f times that of the low degree.
The two low-degree weights may include arbitrary positive gains. -/
theorem onePair {f r s x y : ℝ} (growth : f*r ≤ s)
    (hx : 0 ≤ x) (hy : 0 ≤ y) :
    f*(r*x)*y ≤ x*(s*y) := by
  nlinarith [mul_le_mul_of_nonneg_right growth (mul_nonneg hx hy)]

/-- Every pair of labels contributes. No matched split into pairs,
common brightness, or independent samples are required for this step. -/
theorem combine {I J : Type*} (a : Finset I) (b : Finset J)
    (x y : I → ℝ) (u v : J → ℝ) (f : ℝ)
    (h : ∀ i ∈ a, ∀ j ∈ b, f*y i*u j ≤ x i*v j) :
    f*(∑ i ∈ a, y i)*(∑ j ∈ b, u j) ≤ (∑ i ∈ a, x i)*(∑ j ∈ b, v j) := by
  rw [Finset.mul_sum a y f, Finset.sum_mul, Finset.sum_mul]
  exact Finset.sum_le_sum fun i hi => by
    rw [Finset.mul_sum, Finset.mul_sum]
    exact Finset.sum_le_sum (h i hi)

/-- Apply simultaneous confidence limits to the two products. -/
theorem interval {x y u v X Y U V f : ℝ}
    (h : f*y*u ≤ x*v) (hf : 0 ≤ f) (hx : 0 ≤ x) (hv : 0 ≤ v)
    (hy : 0 < Y) (hu : 0 < U) (a : x ≤ X) (b : Y ≤ y)
    (c : U ≤ u) (d : v ≤ V) : f*(Y*U) ≤ X*V := by
  rw [← mul_assoc]
  exact (mul_le_mul (mul_le_mul_of_nonneg_left b hf) c hu.le
    (mul_nonneg hf (hy.le.trans b))).trans (h.trans (mul_le_mul a d hv (hx.trans a)))

assert_no_sorry response
assert_no_sorry invisible
assert_no_sorry factor
assert_no_sorry onePair
assert_no_sorry combine
assert_no_sorry interval
end Loom.Moments
