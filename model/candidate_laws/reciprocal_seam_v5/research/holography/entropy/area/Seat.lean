import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Fixed-volume obstructions for two Euclidean readings of the booked v5 angular assay.
No physical volume, straight ray or proper area calibration is inferred here. -/

namespace V5Seat

open Real

/-- The volume-normalized form of three-term AM-GM. -/
theorem sum_three (x y z : ℝ) (hx : 0 < x) (hy : 0 < y) (h : x*y*z=1) :
    3 ≤ x+y+z := by
  let u := √(x*y)
  have hu : 0 < u := Real.sqrt_pos_of_pos (mul_pos hx hy)
  have hu₂ : u^2 = x*y := Real.sq_sqrt (mul_pos hx hy).le
  have hxy : 2*u ≤ x+y := by
    by_contra! hlt
    have hh := mul_lt_mul_of_pos_right hlt (show 0 < 2*u+x+y by linarith)
    nlinarith [sq_nonneg (x-y)]
  have hh : 0 ≤ u^2 * (2*u+z-3) := by
    rw [show u^2 * (2*u+z-3) = (u-1)^2 * (2*u+1) by
      have hv : u^2*z=1 := by rw [hu₂,h]
      linear_combination hv]
    exact mul_nonneg (sq_nonneg _) (by linarith)
  have := nonneg_of_mul_nonneg_right hh (pow_pos hu 2)
  linarith

/-- x,y,z are pairwise products of the three ranges, divided by their geometric mean.
p and q are respectively the diagonal and off-diagonal Gram entries of the three
outward ray cross products, with q ≥ 0. B is twice the outer face area. -/
theorem tetrahedron (x y z p q B : ℝ) (hx : 0 < x) (hy : 0 < y) (hz : 0 < z)
    (h : x*y*z=1) (hp : 0 ≤ p) (hq : 0 ≤ q) (hb : 0 ≤ B)
    (cross : B^2 = p*(x^2+y^2+z^2) + 2*q*(x*y+y*z+z*x)) :
    3*√p + √(3*p+6*q) ≤ √p*(x+y+z)+B := by
  have s := sum_three x y z hx hy h
  have s₂ := sum_three (x^2) (y^2) (z^2) (pow_pos hx 2) (pow_pos hy 2) (by
    rw [← mul_pow, ← mul_pow,h,one_pow])
  have s₃ := sum_three (x*y) (y*z) (z*x) (mul_pos hx hy) (mul_pos hy hz) (by
    rw [show x*y*(y*z)*(z*x)=(x*y*z)^2 by ring,h,one_pow])
  have below : 3*p + 6*q ≤ B^2 := by
    rw [cross]
    linarith [mul_le_mul_of_nonneg_left s₂ hp, mul_le_mul_of_nonneg_left s₃ hq]
  have br := Real.sqrt_le_sqrt below
  rw [Real.sqrt_sq hb] at br
  linarith [mul_le_mul_of_nonneg_left s (Real.sqrt_nonneg p)]

/-- A is total area, V volume, u sums the radial components divided by common radius. -/
theorem regular_response (A V dA dV u : ℝ)
    (h₁ : 6*dA = A*u) (h₂ : 4*dV = V*u) :
    3*V*dA = 2*A*dV := by
  linear_combination V/2*h₁ - A/2*h₂

theorem regular_conflict (A V dA dV w η : ℝ) (hv : 0 < V)
    (response : 3*V*dA = 2*A*dV) (fixed : dV = 0) (source : w ≠ 0) :
    8*log 5*w + η*dA ≠ 0 := by
  rw [fixed,mul_zero] at response
  have h₁ := (mul_eq_zero.mp response).resolve_left (mul_pos (by norm_num) hv).ne'
  rw [h₁,mul_zero,add_zero]
  exact mul_ne_zero (mul_ne_zero (by norm_num) (Real.log_pos (by norm_num)).ne') source

/-- The delay change t is fractional, measured on a separate round-trip clock.
The first hypothesis is the linearized fixed-volume, round static metric calibration.
The second hypothesis is the independently tested entropy relation. -/
theorem static_response (A dA t w η : ℝ)
    (round : 6*A*t + 7*dA = 0) (balance : 8*log 5*w + η*dA = 0) :
    η*A*t = 28/3*log 5*w := by
  linear_combination η/6*round - (7/6)*balance

/-- Error propagation for finite positive area-to-delay sensitivity J.
The detector error is stated in area-weighted units on the same variation. -/
theorem delay_residual (observed A dA w η J ε δ : ℝ) (hj : 0 ≤ J)
    (timing : |η*A*observed + J*(η*dA)| ≤ δ)
    (entropy : |8*log 5*w + η*dA| ≤ ε) :
    |η*A*observed - 8*J*log 5*w| ≤ δ + J*ε := by
  rw [abs_le] at *
  constructor <;> linarith [mul_le_mul_of_nonneg_left entropy.1 hj,
    mul_le_mul_of_nonneg_left entropy.2 hj]

assert_no_sorry delay_residual
assert_no_sorry sum_three
assert_no_sorry tetrahedron
assert_no_sorry regular_response
assert_no_sorry regular_conflict
assert_no_sorry static_response

end V5Seat
