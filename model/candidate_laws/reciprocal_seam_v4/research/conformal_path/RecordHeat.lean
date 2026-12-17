import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra used in the equal-time comparison of Section 19.
These are scalar form and rate inequalities. The heat flow, conditional
laws and spectral density assumptions are analytic inputs. -/
namespace ReciprocalSeamV4.RecordHeat

/-- Complete the square on an energy component in the lower form bound. -/
theorem estimator (x y r : ℝ) :
    (1+r)*((x-y)^2+r*y^2)-r*x^2 = ((1+r)*y-x)^2 := by ring

/-- Bound the integrated conditional variance after taking square roots. -/
theorem loss (a b η : ℝ) (hη : η < 1)
    (ineq : a ≤ b + η * a) : a ≤ b/(1-η) := by
  apply (le_div_iff₀ (by linarith : 0 < 1-η)).mpr
  linarith

/-- Convert two form estimates to a bracket. The width and frequency
errors are included in C before using this lemma. -/
theorem bracket (g Δ τ C : ℝ) (hC : 0 < C) (hτ : τ*g < 1)
    (h : Δ ≤ g*(1+τ*Δ)) (hu : g ≤ C*Δ) :
    g/C ≤ Δ ∧ Δ ≤ g/(1-τ*g) := by
  constructor
  · apply (div_le_iff₀ hC).mpr
    linarith
  · apply (le_div_iff₀ (by linarith : 0 < 1-τ*g)).mpr
    linarith

/-- Numerator of the resolvent error for the upper form comparison
with C = c² and nonnegative scaled energy x. -/
theorem upper_resolvent (x c : ℝ) (hc : 1 ≤ c) :
    (1+c)*(c^2-1)*x ≤ (c-1)*(1+x)*(1+c^2*x) := by
  linarith [mul_nonneg (sub_nonneg.mpr hc) (sq_nonneg (1-c*x))]

theorem lower_resolvent (x u τ : ℝ) (hx : 0 ≤ x)
    (hu : 0 ≤ u) (ht : 0 ≤ τ) :
    τ*u*x^2*(u+τ) ≤ τ*(1+u*x)*(1+(u+τ)*x) := by
  linarith [mul_nonneg (mul_nonneg ht hu) hx, mul_nonneg (sq_nonneg τ) hx]

/-- Extra precision in the equal-time table is needed to resolve a small
dimensionless gap. A multiplicative error propagates through a quotient. -/
theorem table_error (v r v' r' a b : ℝ)
    (hv : 0 < v) (hv' : 0 < v') (ha : 0 < a) (hr : 0 ≤ r)
    (hb : 0 ≤ b) (h1 : a*v ≤ v') (h2 : r' ≤ b*r) :
    r'/v' ≤ (b*r)/(a*v) := by
  apply (div_le_div_iff₀ hv' (mul_pos ha hv)).mpr
  exact le_trans (mul_le_mul_of_nonneg_right h2 (mul_pos ha hv).le)
    (mul_le_mul_of_nonneg_left h1 (mul_nonneg hb hr))

assert_no_sorry estimator
assert_no_sorry loss
assert_no_sorry bracket
assert_no_sorry upper_resolvent
assert_no_sorry lower_resolvent
assert_no_sorry table_error
end ReciprocalSeamV4.RecordHeat
