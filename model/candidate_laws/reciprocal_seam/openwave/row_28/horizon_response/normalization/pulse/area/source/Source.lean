import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! The radial Einstein equation on a supported spherical sector.
The area scale, radial pressure, optical and spatial readings each need
their own physical correspondence to the records. -/
namespace ReciprocalSeam.PulseSource
set_option autoImplicit false

/-- P is dr/dℓ, w is r times the support acceleration,
J the optical derivative of circumference radius.
L is Λr², z is −8πG r² times the radial pressure. -/
theorem radial {P J w L z : ℝ} (optics : J = P-w)
    (einstein : P^2-1 + 2*P*w + L = -z) :
    2*P*J-3*P^2 = L-1+z := by
  linear_combination 2*P*optics - einstein

/-- The operating radius L=2 permits a one-sided test using J alone. -/
theorem critical {P J z : ℝ} (h : 2*P*J-3*P^2 = (2:ℝ)-1+z) :
    J^2 - 3 = 3*z + (J-3*P)^2 := by
  linear_combination 3*h

theorem positive_response {P J z : ℝ}
    (h : 2*P*J-3*P^2 = (2:ℝ)-1+z) (pos : 0 < z) : 3 < J^2 := by
  linarith only [critical h, pos, sq_nonneg (J-3*P)]

/-- On a radius allowed to shift, unchanged turns would require a smaller radius. -/
theorem displaced {P J z L : ℝ}
    (h : 2*P*J-3*P^2 = L-1+z) (same : J^2=3) : L+z ≤ 2 := by
  nlinarith only [h, same, sq_nonneg (J-3*P)]

/-- First variation at fixed L=2. B is d(J²), v is d(z).
The unknown derivative u of P cancels. -/
theorem first_variation {P J u t B v : ℝ}
    (operating : J=3*P)
    (radialSlope : 2*u*J + 2*P*t - 6*P*u = v)
    (sqSlope : B=2*J*t) : B=3*v := by
  subst J
  linear_combination sqSlope + 3*radialSlope

/-- For two electric units, one spatial and one optical comparison suffice.
p is π and S is the blank horizon entropy. -/
theorem finite_scale {S P J z p α : ℝ}
    (h : 2*P*J-3*P^2 = 2-1+z)
    (field : S*z = 6*p*α) (pos : 0 < z) :
    S = 6*p*α / (2*P*J-3*P^2-1) := by
  have h' : 2*P*J-3*P^2-1=z := by linarith only [h]
  rw [h',eq_div_iff pos.ne']
  exact field

assert_no_sorry radial
assert_no_sorry critical
assert_no_sorry positive_response
assert_no_sorry displaced
assert_no_sorry first_variation
assert_no_sorry finite_scale
end ReciprocalSeam.PulseSource
