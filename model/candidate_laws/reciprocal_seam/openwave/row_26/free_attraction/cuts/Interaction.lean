import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Variable enrollment. Finite scalar identities underlying the dipolar
    optical contrast and the sign of the vacuum energy combination. -/

namespace OPH.ReciprocalSeam.Cuts

open Finset

/-- A scalar correction accompanied by its opposite is neutral on that pair. -/
theorem closed_pair (a b s : ℝ) : (a+s)+(b-s) = a+b := by ring

/-- Sherman–Morrison response along the lost electric edge, in contraction
    with any common receiving functional. The old voltage is b and R is the
    full-fan return on a unit drop. -/
theorem restored_drop {R b u : ℝ} (hR : R < 1) (h : u = b + R*u) :
    u = b / (1-R) := by
  apply (eq_div_iff (by linarith : 1-R ≠ 0)).2
  nlinarith

/-- Enforcing zero jump at a merged face. -/
theorem constraint (v r : ℝ) (hr : 0 < r) : v - r * (v/r) = 0 := by
  field_simp
  ring

/-- A uniform scalar response survives any such difference constraint. -/
theorem common (x p q r : ℝ) : x - p * ((q-q)/r) = x := by simp

/-- The two resolvents needed for the registered h=1/3 oscillator
    are positive on its allowed nonnegative spectrum. -/
theorem stable_factors {w u : ℝ} (hw : 0 ≤ w) (cap : w ≤ 9) (hu : 0 < u) :
    0 < w+u ∧ 0 < 36+u-w := by constructor <;> linarith

theorem split_quadratic (w u s : ℝ) (hu : u*(36+u) = 36*s^2) :
    s^2 + w*(1-w/36) = (w+u)*(36+u-w)/36 := by
  nlinarith

/-- Ratio of the joint Gram determinant to both single factors. -/
theorem gram_ratio (a b z : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (a*b-z*z)/(a*b) = 1-z^2/(a*b) := by
  field_simp

theorem gram_log_negative {a b z : ℝ} (ha : 0 < a) (hb : 0 < b)
    (positive : 0 < a*b-z*z) (coupled : z ≠ 0) :
    Real.log ((a*b-z*z)/(a*b)) < 0 := by
  apply Real.log_neg (div_pos positive (mul_pos ha hb))
  rw [div_lt_one (mul_pos ha hb)]
  nlinarith [sq_pos_of_ne_zero coupled]

theorem gram_log_nonpositive {a b z : ℝ} (ha : 0 < a) (hb : 0 < b)
    (positive : 0 < a*b-z*z) :
    Real.log ((a*b-z*z)/(a*b)) ≤ 0 := by
  apply Real.log_nonpos (le_of_lt (div_pos positive (mul_pos ha hb)))
  rw [div_le_one (mul_pos ha hb)]
  nlinarith [sq_nonneg z]

/-- Every positive quadrature preserves this sign. -/
theorem weighted_sign {I : Type*} [Fintype I] (weight low high : I → ℝ)
    (p : ∀ i, 0 ≤ weight i) (h : ∀ i, low i ≤ 0) (k : ∀ i, high i ≤ 0) :
    ∑ i, weight i * (low i + high i) ≤ 0 := by
  exact sum_nonpos fun i _ => mul_nonpos_of_nonneg_of_nonpos (p i) (add_nonpos (h i) (k i))

/-- Local electric, face and circulation variances recover the conserved
    quadratic when the raw flux variance is stationary. -/
theorem local_energy (E P EP K h : ℝ)
    (stationary : P - 2*h*EP + h^2*K = P) :
    (E+P-h*EP)/2 = (E+P-h^2*K/2)/2 := by
  linarith

/-- One unit of each cut's self energy may be changed by any calibration.
    The four-preparation difference cancels arbitrary independent offsets. -/
theorem cancellation (base a b both u v w : ℝ) :
    ((both+u+v+w)+(base+u)-(a+u+v)-(b+u+w)) = both+base-a-b := by ring

assert_no_sorry closed_pair
assert_no_sorry restored_drop
assert_no_sorry constraint
assert_no_sorry common
assert_no_sorry stable_factors
assert_no_sorry split_quadratic
assert_no_sorry gram_ratio
assert_no_sorry gram_log_negative
assert_no_sorry gram_log_nonpositive
assert_no_sorry weighted_sign
assert_no_sorry local_energy
assert_no_sorry cancellation

end OPH.ReciprocalSeam.Cuts
