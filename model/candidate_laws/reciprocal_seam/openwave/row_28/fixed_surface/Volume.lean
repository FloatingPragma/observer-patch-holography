import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

namespace StaticVolume

/-- A is proper area, B is 4π, V is strip four-volume per unit central
    proper duration. The horizon flux, boundary integral and maximum
    principle enter as separate hypotheses. -/
theorem lower {A B V Λ k : ℝ}
    (a : 0 < A) (l : 0 < Λ) (flux : Λ*V = k*A)
    (boundary : Λ*A ≤ 3*B) (pressure : Λ ≤ 3*k^2) :
    A^3 ≤ 9*B*V^2 := by
  have f : Λ^2*V^2 = k^2*A^2 := by
    linear_combination (Λ*V + k*A)*flux
  have g : A^2 ≤ 3*Λ*V^2 := by
    apply le_of_mul_le_mul_left _ l
    nlinarith only [f, mul_le_mul_of_nonneg_right pressure (sq_nonneg A)]
  nlinarith only [mul_le_mul_of_nonneg_left g a.le,
    mul_le_mul_of_nonneg_right boundary (sq_nonneg V)]

theorem equality {A B V Λ k : ℝ}
    (v : 0 < V) (a : 0 < A) (l : 0 < Λ) (flux : Λ*V = k*A)
    (pressure : Λ ≤ 3*k^2) (sat : 9*B*V^2 ≤ A^3) :
    3*B ≤ Λ*A := by
  have f : Λ^2*V^2 = k^2*A^2 := by
    linear_combination (Λ*V + k*A)*flux
  have g : A^2 ≤ 3*Λ*V^2 := by
    apply le_of_mul_le_mul_left _ l
    nlinarith only [f, mul_le_mul_of_nonneg_right pressure (sq_nonneg A)]
  apply le_of_mul_le_mul_right _ (mul_pos v v)
  nlinarith only [sat, mul_le_mul_of_nonneg_left g a.le]

/-- If a fraction p of the strip lies inside optical radius r, no single
    common volume calibration can change this bound. -/
theorem local_bound {A B V p r : ℝ}
    (b : 0 < B) (v : 0 < V) (s : 0 ≤ p)
    (total : A^3 ≤ 9*B*V^2) (ball : 3*p*V ≤ B*r^3) :
    p^2*A^3 ≤ B^3*r^6 := by
  have h : 0 ≤ 3*p*V := mul_nonneg (mul_nonneg (by norm_num) s) v.le
  have g := mul_self_le_mul_self h ball
  nlinarith only [mul_le_mul_of_nonneg_left total (sq_nonneg p),
    mul_le_mul_of_nonneg_left g b.le]

assert_no_sorry lower
assert_no_sorry equality
assert_no_sorry local_bound
end StaticVolume
