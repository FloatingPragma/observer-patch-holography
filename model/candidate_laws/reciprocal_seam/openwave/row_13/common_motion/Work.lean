import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false
namespace ReciprocalSeam.CommonMotion

/-- In one placement U and V are squared lengths of the uniform and
remaining parts. The cross term c obeys the variance bound by Cauchy. -/
theorem variance (w m s U V c : ℝ)
    (hs : 0 ≤ s) (hu : 0 ≤ U) (hv : 0 ≤ V)
    (cross : c^2 ≤ s*U*V) (price : m*U + 2*c ≤ w) :
    (m-s/1100)*U - 1100*V ≤ w := by
  have h : 0 ≤ s*U + 1100^2*V := by linarith [mul_nonneg hs hu]
  have aux : -(s*U + 1100^2*V) ≤ 2200*c := by
    by_contra! bad
    have hneg : 0 < -(2200*c) - (s*U+1100^2*V) := by linarith
    have hpos : 0 < -(2200*c) + (s*U+1100^2*V) := by linarith
    nlinarith [mul_pos hneg hpos, sq_nonneg (s*U - 1100^2*V)]
  linarith

/-- Sum the per-placement bounds and charge every failure as zero. -/
theorem atScore (W U V S F d : ℝ)
    (weight : U+V ≤ 1) (signal : S ≤ 8*U+5*V)
    (observed : 8-d ≤ S) (positive : 0 ≤ F)
    (total : F*U-1100*V ≤ W) :
    F*(1-d/3)-1100*d/3 ≤ W := by
  have uniform : 1-d/3 ≤ U := by linarith
  linarith [mul_le_mul_of_nonneg_left uniform positive]

/-- Arbitrary positive penalty. Use a precomputed reduced coefficient
k satisfying L*(m-k) = s. -/
theorem penalty (w m s U V c k L : ℝ) (h : 0 < L)
    (hs : 0 ≤ s) (hu : 0 ≤ U) (hv : 0 ≤ V)
    (cross : c^2 ≤ s*U*V) (price : m*U + 2*c ≤ w) (reduction : L*(m-k) = s) :
    k*U - L*V ≤ w := by
  have hi : 0 ≤ s*U + L^2*V := add_nonneg (mul_nonneg hs hu) (mul_nonneg (sq_nonneg L) hv)
  have aux : -(s*U + L^2*V) ≤ 2*L*c := by
    by_contra! bad
    have hn : 0 < -(2*L*c) - (s*U+L^2*V) := by linarith
    have hp : 0 < -(2*L*c) + (s*U+L^2*V) := by linarith
    nlinarith [mul_pos hn hp, sq_nonneg (s*U - L^2*V), mul_le_mul_of_nonneg_left cross (sq_nonneg L)]
  apply le_of_mul_le_mul_left _ h
  nlinarith [congrArg (fun t => t*U) reduction, mul_le_mul_of_nonneg_left price (le_of_lt h)]

/-- Include every failed inventory in the loss probability p. -/
theorem loss (p f V c s L D W B : ℝ) (hs : 0 < s) (hl : 0 < L)
    (hf : 0 ≤ f) (gap : 8*f + 3*V ≤ D)
    (work : c*(1-p) + s*(p-f) - (s+L)*V ≤ W) (budget : W ≤ B) :
    (s-c)*p ≤ B-c + (s+L)*D/3 := by
  have h := mul_le_mul_of_nonneg_left gap (show 0 ≤ s+L by linarith)
  nlinarith [mul_nonneg (le_of_lt hs) hf, mul_nonneg (le_of_lt hl) hf]

assert_no_sorry loss
assert_no_sorry penalty
assert_no_sorry variance
assert_no_sorry atScore
end ReciprocalSeam.CommonMotion
