import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar implications for a passing pulse. The conformal chart,
free clock, sight lines and time assignment are physical hypotheses. -/
namespace PassingRay

theorem linear_bearing {x b r t u l w : ℝ} (nz : b ≠ 0)
    (path : x = u-l) (arrival : t = u+r) (cot : w = (r+x)/b) :
    b*w = t-l := by
  rw [cot, mul_div_cancel₀ _ nz, path, arrival]
  ring

/-- u,v,w,z include the four endpoint factors and the common scale. -/
theorem transfer {a b c d u v w z i j k l : ℝ}
    (one : a*u*v = j-i) (two : b*w*z = l-k)
    (three : c*u*w = k-i) (four : d*v*z = l-j) :
    (a*b)*((k-i)*(l-j)) = (c*d)*((j-i)*(l-k)) := by
  rw [← one, ← two, ← three, ← four]
  ring

theorem first {q x : ℝ} (pos : 1 < q)
    (hx : x*((q^3-1)*(q^4-q^2)) = (q^2-1)*(q^4-q^3)) :
    x*(q^2+q+1) = q := by
  have h : 0 < q^2*(q-1)^2*(q+1) := by
    have h1 : 0 < q := by linarith
    exact mul_pos (mul_pos (pow_pos h1 _) (pow_pos (sub_pos.mpr pos) _)) (by linarith)
  apply mul_right_cancel₀ h.ne'
  linear_combination hx

theorem second {q y : ℝ} (pos : 1 < q)
    (hy : y*((q^4-q^2)*(q^5-q^3)) = (q^3-q^2)*(q^5-q^4)) :
    y*(q+1)^2 = q := by
  have h : 0 < q^5*(q-1)^2 := by
    have h1 : 0 < q := by linarith
    exact mul_pos (pow_pos h1 _) (pow_pos (sub_pos.mpr pos) _)
  apply mul_right_cancel₀ h.ne'
  linear_combination hy

theorem prediction {q x y : ℝ} (pos : 0 < q)
    (hx : x*(q^2+q+1) = q) (hy : y*(q+1)^2 = q) :
    y*(1+x) = x ∧ 4*y ≤ 1 := by
  constructor
  · apply mul_right_cancel₀ (show 0 < q^2+q+1 by nlinarith [sq_nonneg q]).ne'
    linear_combination (y-1)*hx + hy
  · apply le_of_mul_le_mul_right _ (show 0 < (q+1)^2 by
      exact pow_pos (by linarith) _)
    nlinarith [sq_nonneg (q-1)]

theorem unique {p q x : ℝ} (hp : 1 ≤ p) (hq : 1 ≤ q)
    (a : x*(p^2+p+1) = p) (b : x*(q^2+q+1) = q) : p=q := by
  have h : (p-q)*(p*q-1) = 0 := by
    linear_combination (q^2+q+1)*a - (p^2+p+1)*b
  rcases mul_eq_zero.mp h with h | h
  · linarith
  · nlinarith [mul_nonneg (sub_nonneg.mpr hp) (sub_nonneg.mpr hq)]

assert_no_sorry linear_bearing
assert_no_sorry transfer
assert_no_sorry first
assert_no_sorry second
assert_no_sorry prediction
assert_no_sorry unique

end PassingRay
