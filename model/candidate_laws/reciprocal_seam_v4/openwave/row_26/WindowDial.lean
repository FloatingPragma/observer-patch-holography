import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! For a fixed positive lookback take r = exp(−s) and γ ≥ 1 while
v = 1 − z (γ − 1) stays positive. B is the supplied radiation response
up to a positive factor independent of γ. The sign of γ B'' − B'
tests convexity in γ². This does not identify a local clock. -/

namespace ReciprocalSeam.WindowDial

noncomputable section

def z (r : ℝ) := (1 - r^2) / (2 * r^2)
def a (r : ℝ) := (r^2 + 6*r + 1) / 2
def v (r γ : ℝ) := 1 - z r * (γ - 1)
def w (r γ : ℝ) := (v r γ)⁻¹

def B (r γ : ℝ) :=
  2 * (w r γ)^3 - a r * (w r γ)^2 + 2*r^2 * w r γ

def first (r γ : ℝ) :=
  6*z r * (w r γ)^4 - 2*a r*z r * (w r γ)^3 + 2*r^2*z r * (w r γ)^2

def second (r γ : ℝ) :=
  24*(z r)^2 * (w r γ)^5 - 6*a r*(z r)^2 * (w r γ)^4 +
    4*r^2*(z r)^2 * (w r γ)^3

theorem substitutions {r : ℝ} (hr : 0 < r) (γ : ℝ) :
    (1 + r^2) / (2*r) - γ * ((1 - r^2) / (2*r)) = r * v r γ ∧
    r * ((1 + r^2) / (2*r) + 3) = a r := by
  unfold a v z
  constructor <;> field_simp <;> ring

private theorem reciprocal {r γ : ℝ} (hv : 0 < v r γ) :
    HasDerivAt (w r) (z r * (w r γ)^2) γ := by
  have h : HasDerivAt (v r) (-(z r * 1)) γ :=
    (((hasDerivAt_id' γ).sub_const (1 : ℝ)).const_mul (z r)).const_sub 1
  have hi := h.inv hv.ne'
  rw [show - -(z r * 1) / (v r γ)^2 = z r * (w r γ)^2 by
    unfold w
    rw [inv_pow, ← div_eq_mul_inv, neg_neg, mul_one]] at hi
  exact hi

theorem first_derivative {r γ : ℝ} (hv : 0 < v r γ) :
    HasDerivAt (B r) (first r γ) γ := by
  have h := reciprocal hv
  have h₁ := (((h.fun_pow 3).const_mul (2 : ℝ)).sub
    ((h.fun_pow 2).const_mul (a r))).add (h.const_mul (2*r^2))
  convert h₁ using 1
  unfold first
  ring

theorem second_derivative {r γ : ℝ} (hv : 0 < v r γ) :
    HasDerivAt (first r) (second r γ) γ := by
  have h := reciprocal hv
  have h₂ := (((h.fun_pow 4).const_mul (6*z r)).sub
    ((h.fun_pow 3).const_mul (2*a r*z r))).add ((h.fun_pow 2).const_mul (2*r^2*z r))
  convert h₂ using 1
  unfold second
  ring

/-- Polynomial numerator of (γ B'' − B') v⁵/z, where t = v. -/
def numerator (r t : ℝ) :=
  (z r + 1 - t) * (24 - 6*a r*t + 4*r^2*t^2) - t * (6 - 2*a r*t + 2*r^2*t^2)

theorem factor {r γ : ℝ} (hv : 0 < v r γ) :
    γ * second r γ - first r γ = z r * numerator r (v r γ) / (v r γ)^5 := by
  unfold first second w numerator
  field_simp
  rw [show z r + 1 - v r γ = γ * z r by unfold v; ring]
  ring

theorem at_rest {r : ℝ} (hr : 0 < r) :
    numerator r 1 = 3*(1-r)^2*(7+8*r-r^2)/(2*r^2) := by
  unfold numerator z a
  field_simp
  ring

theorem remainder (r t : ℝ) :
    numerator r t - numerator r 1 =
      (1-t) * (z r * (3 + r*(18-5*r) + 4*r^2*(1-t)) +
        6*(1-t)*(4-t) + (1-r)*((5-r)+(20-4*r)*t+6*(1+r)*t*(1-t))) := by
  unfold numerator a
  ring

/-- Strictly positive on the full future-directed boost range admitted by
the chosen past window. This proof compares numerators directly to rest. -/
theorem strict_sign {r γ : ℝ} (hr : 0 < r) (hs : r < 1) (hγ : 1 ≤ γ)
    (hv : 0 < v r γ) :
    0 < γ * second r γ - first r γ := by
  have h1 : 0 < 1 - r := sub_pos.mpr hs
  have hz : 0 < z r := div_pos (by nlinarith) (by positivity)
  have ht : 0 ≤ 1 - v r γ := by
    unfold v
    rw [sub_sub_cancel]
    exact mul_nonneg hz.le (sub_nonneg.mpr hγ)
  have hd : 0 ≤ numerator r (v r γ) - numerator r 1 := by
    rw [remainder]
    have h₁ : 0 < 18 - 5*r := by linarith
    have h₂ : 0 < 4 - v r γ := by linarith
    have h₃ : 0 < 5 - r := by linarith
    have h₄ : 0 < 20 - 4*r := by linarith
    positivity
  have hp : 0 < numerator r 1 := by
    rw [at_rest hr]
    have hx : 0 < 7 + 8*r - r^2 := by nlinarith
    positivity
  have hpos := lt_of_lt_of_le hp (sub_nonneg.mp hd)
  rw [factor hv]
  positivity

assert_no_sorry substitutions
assert_no_sorry first_derivative
assert_no_sorry second_derivative
assert_no_sorry factor
assert_no_sorry at_rest
assert_no_sorry remainder
assert_no_sorry strict_sign

end
end ReciprocalSeam.WindowDial
