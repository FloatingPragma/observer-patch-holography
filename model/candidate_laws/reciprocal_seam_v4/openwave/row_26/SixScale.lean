import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Conditional six-holder stress test. A is the action per score per
continuing count, z the proposed link length per count duration in light
units. The two trace equations assume a longitudinal stress with no omitted
contribution and identify its trace with the ordinary duration exposure. -/

namespace ReciprocalSeam.SixScale

/-- The inner and outer contrasts both have mean exposure p/24 per
count. Only the outer one has a longitudinal pressure change. -/
theorem forced {p z A : ℝ} (hp : 0 < p) (hz : 0 < z)
    (inner : A/3 = p/24) (outer : A*(5/6-z^2/2) = p/24) :
    A = p/8 ∧ z = 1 := by
  have hA : A = p/8 := by linarith
  have pos : 0 < A := by linarith
  have same : A*(z+1)*(z-1) = 0 := by linarith only [inner, outer]
  have left : 0 < A*(z+1) := mul_pos pos (by linarith)
  exact ⟨hA, sub_eq_zero.mp ((mul_eq_zero.mp same).resolve_left left.ne')⟩

theorem incompatible {p z A B : ℝ} (hz : 0 < z) (hB : 0 < B)
    (small : B < p/8) (kernel : z*A = B)
    (inner : A/3 = p/24) (outer : A*(5/6-z^2/2) = p/24) : False := by
  obtain ⟨hA, h⟩ := forced (by linarith : 0 < p) hz inner outer
  rw [h, one_mul, hA] at kernel
  linarith

/-- No choice of positive clock spacing can make both residuals small.
The bound uses exact rational inequalities for π and log 2. -/
theorem residual {z A : ℝ} (hz : 0 < z)
    (kernel : z*A = Real.log 2 / (400*Real.pi)) :
    0.0560996 < max |A/3 - Real.pi/24| |A*(5/6-z^2/2) - Real.pi/24| := by
  have hp := Real.pi_gt_d6
  have small : z*A < 0.0006 := by
    rw [kernel]
    apply (div_lt_iff₀ (by linarith : 0 < 400*Real.pi)).mpr
    linarith only [hp, Real.log_two_lt_d9]
  by_contra! h
  obtain ⟨hi,ho⟩ := max_le_iff.mp h
  have lower := (abs_le.mp hi).1
  have upper := (abs_le.mp ho).2
  have gain : 0.2 < A := by linarith only [lower, hp]
  have spacing : z < 0.003 := by
    linarith only [small, mul_lt_mul_of_pos_left gain hz]
  have price : A*z^2 < 0.0000018 := by
    linarith only [spacing, mul_lt_mul_of_pos_left small hz]
  linarith only [lower, upper, price, hp]

assert_no_sorry forced
assert_no_sorry incompatible
assert_no_sorry residual

end ReciprocalSeam.SixScale
