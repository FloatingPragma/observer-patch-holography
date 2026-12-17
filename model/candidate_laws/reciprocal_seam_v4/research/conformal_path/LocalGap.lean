import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar parts of Sections 20 and 21. The spectral density,
gauge model, measurement bounds and analytic domain hypotheses are
external to these calculations. -/
namespace ReciprocalSeamV4.LocalGap

/-- A strict filtered comparison survives perturbations of both forms.
The caller checks that the lower denominator remains positive. -/
theorem filtered_margin (q v e B δ : ℝ)
    (h : (1 + q) * B * δ < q * v - e) :
    e + B * δ < q * (v - B * δ) := by linarith

/-- Ratio after summing the Laguerre terms. Here h is choose (N+9) 9. -/
theorem filter_ratio (n h : ℝ) (hn : 0 ≤ n) (hh : 0 < h) :
    8 * h / ((n + 10) * h / 10 + n * h / 10) = 40 / (n + 5) := by
  have hp : 0 < (n + 10) * h / 10 + n * h / 10 := by
    linarith [mul_nonneg hn hh.le]
  apply (div_eq_div_iff hp.ne' (by linarith : n + 5 ≠ 0)).mpr
  ring

/-- Even minus odd spectral weights on the two grids, before division by 8.
The phase variables may be complex. Each factor has a double zero. -/
theorem two_grids {R : Type*} [CommRing R] (x y : R) :
    (1 + x^2 + y^2 + x^2*y^2 + 4*x*y) -
    (2*x + 2*y + 2*x^2*y + 2*x*y^2) = (1-x)^2*(1-y)^2 := by ring

/-- Halfway signal with joint timing and instrument error. -/
theorem joint_sign (p d e : ℝ)
    (hp : 0.89 * (3/4) * 0.92 ≤ p) (hd : d ≤ 0.015 + 0.005)
    (he : e ≤ 0.36) : 0 < p - 12*d - e := by linarith

/-- Both terms meeting the first square enter the stationarity equation. -/
theorem calibrate (b u v t w r : ℝ)
    (h : 12*u*v = b*(u*(w+r) - v*(v+t))) :
    24*u*v = b*(2*(u*w - v*v) + 2*(u*r - v*t)) := by
  linarith

/-- Bound the coupling with independent errors on numerator and denominator. -/
theorem calibration_interval (b N D ε η : ℝ)
    (hη : 0 ≤ η) (hd : η < D) (lo : N - ε ≤ b * (D + η))
    (hi : b * (D - η) ≤ N + ε) :
    (N - ε)/(D + η) ≤ b ∧ b ≤ (N + ε)/(D - η) := by
  constructor
  · exact (div_le_iff₀ (by linarith : 0 < D + η)).mpr lo
  · exact (le_div_iff₀ (by linarith : 0 < D - η)).mpr hi

/-- Electric energy on the two-square polynomial quotient. -/
def electric (i j k : ℝ) : ℝ :=
  4*i*(i+2) + 4*j*(j+2) + 6*k*(k+2) + 2*i*j + 6*(i+j)*k

theorem electric_tail (i j k : ℝ) (hi : 0 ≤ i) (hj : 0 ≤ j) (hk : 0 ≤ k) :
    5*(i+j+k)^2 + 16*(i+j+k) ≤ 2*electric i j k := by
  unfold electric
  linarith [sq_nonneg (i-j), sq_nonneg k, mul_nonneg hk (add_nonneg hi hj)]

/-- Scalar form bound across the retained space and its orthogonal complement. -/
theorem tail_shift (x y c d : ℝ) (hd : 0 < d) :
    2*c*x*y ≤ (c^2/d)*x^2 + d*y^2 := by
  rw [div_mul_eq_mul_div]
  apply sub_le_iff_le_add.mp
  apply (le_div_iff₀ hd).mpr
  linarith [sq_nonneg (c*x-d*y)]

assert_no_sorry filtered_margin
assert_no_sorry filter_ratio
assert_no_sorry two_grids
assert_no_sorry joint_sign
assert_no_sorry calibrate
assert_no_sorry calibration_interval
assert_no_sorry electric_tail
assert_no_sorry tail_shift
end ReciprocalSeamV4.LocalGap
