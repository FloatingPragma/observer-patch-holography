import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-!
One aperture is a one-stock price on the 105 openings. Treating it as a
proper surface and identifying its information loss with a horizon cost
are separate hypotheses. The motions below use a static weak sphere.
-/

set_option autoImplicit false

namespace ScreenFraction

open Real Finset

/-- On this aperture A_i = 2 - (L57-L77)^2 in hexagons. A matched ordinary
stock witness excludes a first-order change of the selected area. -/
theorem witness {I : Type*} [Fintype I] (d A L : I → ℝ)
    (reading : ∀ i, A i = 2 - L i ^ 2)
    (mass : ∑ i, d i = 0) (matched : ∑ i, d i * L i ^ 2 = 0) :
    ∑ i, d i * A i = 0 := by
  simp_rw [reading, mul_sub]
  rw [sum_sub_distrib, ← sum_mul, mass, matched, zero_mul, sub_zero]

/-- At the pilot probabilities the two large sectors each have 49 words,
the small sector has 7. H(mask) + mean log capacity loses exactly the
binary divergence on the symmetric path. -/
theorem entropy_deficit (x : ℝ) (hx : 0 < x) (h1 : x < 1) :
    log 105 - ((-x * log x - (1-x)*log ((1-x)/2)) + (2-x)*log 7) =
      x*log (x / (1/15)) + (1-x)*log ((1-x) / (14/15)) := by
  have hy : 1-x ≠ 0 := (sub_pos.mpr h1).ne'
  have h105 : log 105 = log 15 + log 7 := by
    rw [← log_mul (by norm_num : (15 : ℝ) ≠ 0) (by norm_num : (7 : ℝ) ≠ 0)]
    norm_num
  have h14 : log 14 = log 2 + log 7 := by
    rw [← log_mul (by norm_num : (2 : ℝ) ≠ 0) (by norm_num : (7 : ℝ) ≠ 0)]
    norm_num
  rw [log_div hy (by norm_num : (2 : ℝ) ≠ 0), log_div hx.ne' (by norm_num),
    log_div hy (by norm_num : (14 / 15 : ℝ) ≠ 0), log_div (by norm_num : (1 : ℝ) ≠ 0)
    (by norm_num : (15 : ℝ) ≠ 0), log_div (by norm_num : (14 : ℝ) ≠ 0) (by norm_num),
    log_one, h105, h14]
  ring

/-- Leading order. b is the mass length per unit radius. V is the
variance after any linear price controls and n is the logarithmic capacity
per hexagon. r is the horizon radius. m is the ordinary mass length. -/
theorem conditional_scale (b A V n r m x cost : ℝ) (ha : 0 < A) (hr : 0 < r)
    (ball : 2 * A * b = 3 * x)
    (information : x^2 = 2 * V * cost)
    (budget : r * cost = 2 * m * A * n) :
    b^2 = 9 * V * n * m / (A * r) := by
  field_simp
  apply (mul_left_cancel₀ (show (4 * A : ℝ) ≠ 0 by positivity))
  linear_combination (2*A*b+3*x)*r * ball + 9*r * information + 18*V * budget

/-- Dimensionless radial stress from the two normalized moving readings.
The signs of the mixed component cancel. -/
theorem radial_boost (γ β k p mixed up down : ℝ)
    (lorentz : γ^2 * (1 - β^2) = 1)
    (forward : up = γ^2 * (k + 2*β*mixed + β^2*p))
    (reverse : down = γ^2 * (k - 2*β*mixed + β^2*p)) :
    (up + down)/2 - γ^2*k = (γ^2-1)*p := by
  linear_combination forward/2 + reverse/2 - p*lorentz

/-- A conserved number-current readout transforms as gamma. It cannot
supply one nonzero stress tensor at both calibration velocities. -/
theorem current_test (k p : ℝ)
    (one : 5/4*k = (5/4)^2*k + ((5/4)^2-1)*p)
    (two : 5/3*k = (5/3)^2*k + ((5/3)^2-1)*p) :
    k = 0 := by linarith

/-- Averaging products for opposite null directions forces the trace of
spatial stresses to be the negative of the energy on unit directions. -/
theorem opposite_trace {I : Type*} [Fintype I] (f x y z : I → ℝ)
    (unit : ∀ i, (x i)^2 + (y i)^2 + (z i)^2 = 1) :
    (∑ i, - f i * (x i)^2) + (∑ i, - f i * (y i)^2) +
    (∑ i, - f i * (z i)^2) = -∑ i, f i := by
  rw [← sum_add_distrib, ← sum_add_distrib, ← sum_neg_distrib]
  refine sum_congr rfl fun i _ => ?_
  linear_combination -f i * unit i

/-- Rate products of the selected radial arm and the two alternate
partners. d is the signed radial contraction, v is any transverse one.
Both orientations are averaged. Product weighting and the association
of the selected arm to the radial direction are physical hypotheses. -/
theorem paired_rate (γ d v : ℝ) :
    (γ*(1+d) * (γ*(1-d/2+v)) + γ*(1+d) * (γ*(1-d/2-v)) +
     γ*(1-d) * (γ*(1+d/2-v)) + γ*(1-d) * (γ*(1+d/2+v))) / 4 =
      γ^2*(1-d^2/2) := by ring

/-- With no coincidence gate, conditioning on either or both detections
just averages two orientation readings. Each sees the same scalar mask. -/
theorem unchanged_mask (k : ℝ) (a b : ℝ) (h : a + b ≠ 0) :
    (a*k + b*k)/(a+b) = k := by
  rw [← add_mul, mul_div_cancel_left₀ _ h]

/-- The signed two-channel determinant transforms by the product of the
two gains, independently of their pulse amplitudes. -/
theorem product_gain (a b c d i j : ℝ) :
    (i*a)*(j*d) - (i*c)*(j*b) = i*j*(a*d - c*b) := by ring

/-- The calibrated pair detector with radial pressure minus half the
energy has a small positive transverse pressure in exact static equilibrium.
Here betaSq is ordinary circular speed squared, m/r is constant and the
radial derivative of p is -2p/r. -/
theorem transverse_correction (rho p betaSq : ℝ)
    (hydrostatic : -2*(-rho/2) = -(rho-rho/2)*betaSq + 2*(p+rho/2)) :
    p = rho * betaSq / 4 := by linarith

/-- Class: the three separately measured determinant magnitudes with their
directed rate products and a scalar contribution. With one common plane
normal, static spherical conservation fixes one unique combination. The
numbers are projections of the three unit directions at 120 degrees.
The mixed term is rescaled to suppress its common nonzero coefficient. -/
theorem static_pair (a b c s w : ℝ)
    (mass : a+b+c+s = 1)
    (normal : -s = 0)
    (transverse : -3*c/4-s = 0)
    (mixed : a-b = 0)
    (radial : w = -(a+b)/2+c/4-s) :
    a = 1/2 ∧ b = 1/2 ∧ c = 0 ∧ s = 0 ∧ w = -1/2 := by
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  · linarith

/-- For a linear spherical source and a constant pressure ratio, the
normalized response of light is the mean of the spatial and orbit terms. -/
theorem light_closure (b w orbit bend : ℝ)
    (motion : orbit = (1 + w)*b) (optical : bend = (1 + w/2)*b) :
    2*bend - orbit = b := by
  linear_combination 2*optical - motion

assert_no_sorry witness
assert_no_sorry entropy_deficit
assert_no_sorry conditional_scale
assert_no_sorry radial_boost
assert_no_sorry current_test
assert_no_sorry opposite_trace
assert_no_sorry paired_rate
assert_no_sorry unchanged_mask
assert_no_sorry product_gain
assert_no_sorry transverse_correction
assert_no_sorry static_pair
assert_no_sorry light_closure
#print axioms witness
#print axioms entropy_deficit
#print axioms conditional_scale
#print axioms radial_boost
#print axioms current_test
#print axioms opposite_trace
#print axioms paired_rate
#print axioms unchanged_mask
#print axioms product_gain
#print axioms transverse_correction
#print axioms static_pair
#print axioms light_closure

end ScreenFraction
