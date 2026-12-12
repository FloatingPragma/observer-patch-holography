import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Moment inference from nested intervals on the same pulse. The line modular
law, the clock and the identification with physical stress are inputs. -/

namespace ReciprocalSeam.Rim
noncomputable section
set_option autoImplicit false

/-- Central and two longer intervals. E, M and I include the common π.
The two added lengths are u times the original full length. -/
theorem nested (R u E M I S L P : ℝ)
    (centre : R*S = R^2*E-I)
    (left : (1+u)*R*(S+L) = (1+2*u)*R^2*E - 2*u*R*M - I)
    (right : (1+u)*R*(S+P) = (1+2*u)*R^2*E + 2*u*R*M - I) :
    (1+u)*R*(L+P) = 2*u*(R^2*E+I) ∧
    (1+u)*R*(P-L) = 4*u*R*M := by
  constructor
  · linear_combination left + right - 2*(1+u)*centre
  · linear_combination right - left

/-- Normalization by the blank interval clock, before comparing the pulse. -/
theorem normalized (R u E I S L P G : ℝ) (hu : u ≠ 0)
    (centre : R*S = R^2*E-I)
    (joint : (1+u)*R*(L+P) = 2*u*(R^2*E+I))
    (clock : 2*u*G = (1+u)*(L+P)) :
    R*(S+G) = 2*R^2*E ∧ R*(S-G) = -2*I := by
  have h : R*G = R^2*E+I := by
    apply mul_left_cancel₀ (mul_ne_zero (by norm_num : (2:ℝ) ≠ 0) hu)
    linear_combination R*clock + joint
  constructor
  · linear_combination centre + h
  · linear_combination centre - h

/-- The paired residual vanishes for any two widths with the same moment. -/
theorem paired (a b sa sb ga gb I : ℝ)
    (ha : a*(sa-ga) = -2*I) (hb : b*(sb-gb) = -2*I) :
    b*sb-a*sa = b*gb-a*ga := by
  linear_combination hb - ha

/-- Spatial electric reading. The all-sites ceiling and the interior
one-coordinate floor imply this squared bound. -/
theorem spatial (ratio : ℝ)
    (bound : 651077/65536 * ratio^2 ≤ 9*(8731/4096)) :
    ratio < 139/100 := by
  by_contra! h
  nlinarith [sq_nonneg (ratio-139/100)]

assert_no_sorry spatial
assert_no_sorry nested
assert_no_sorry normalized
assert_no_sorry paired
end
end ReciprocalSeam.Rim
