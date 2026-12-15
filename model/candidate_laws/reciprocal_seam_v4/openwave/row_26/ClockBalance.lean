import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two instantaneous reflections at a neighbouring areal radius. The
proper-clock and radial-null identifications are hypotheses. The spacings
are local to each observer. No subtraction between their epochs is used.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ClockBalance.lean -/

namespace ReciprocalSeam.ClockBalance
open Real

/-- First-order coefficients of the logarithms of the send, reflection
and receive spacings. A common spacing drift M and opposite travel terms
cancel in the symmetric comparison. The send comparison alone retains b. -/
theorem spacing {L M R j b : ℝ} (send : L = M - j - b)
    (receive : R = M - j + b) :
    M - (L + R)/2 = j ∧ M - L = j + b := by
  rw [send, receive]
  constructor <;> ring

/-- J is the drive variation of the radial logarithmic lapse gradient,
g its blank value. The short round trip measures the variation e of the
logarithmic radial length at fixed areal separation. -/
theorem release {r q g J e dF m a D : ℝ} (blank : q^2*g = -r)
    (length : dF = -2*q^2*e) (mass : m = -r*dF/2)
    (geodesic : -a = dF*g + q^2*J) (response : D = -r^2*a) :
    D = r^2*(q^2*J + 2*r*e) ∧ m = r*q^2*e := by
  rw [length] at mass geodesic
  constructor
  · linear_combination response + r^2 * geodesic - 2*r^2*e * blank
  · rw [mass]
    ring

/-- The measured mismatch gives exactly the difference between the
release coefficient and the coefficient from the spatial survey. -/
theorem mismatch {r q J e m D : ℝ} (patch : q^2 = 1-r^2)
    (clock : D = r^2*(q^2*J + 2*r*e)) (mass : m = r*q^2*e) :
    D - m = r * (r*q^2*J - (1-3*r^2)*e) := by
  rw [clock, mass, patch]
  ring

theorem agree {r q J e m D : ℝ} (hr : 0 < r) (patch : q^2 = 1-r^2)
    (clock : D = r^2*(q^2*J + 2*r*e)) (mass : m = r*q^2*e) :
    D = m ↔ r*q^2*J = (1-3*r^2)*e := by
  rw [← sub_eq_zero, mismatch patch clock mass, mul_eq_zero,
    or_iff_right hr.ne', sub_eq_zero]

/-- W, V and R are x = 1/q derivatives of the weighted entropy, area
loss and residual. The combined test allows either term to be nonzero. -/
theorem balance {r q J e m D W V R E η : ℝ} (patch : q^2 = 1-r^2)
    (clock : D = r^2*(q^2*J + 2*r*e)) (mass : m = r*q^2*e)
    (source : W = π*E) (area : V = 4*π*m) (central : R = W - η*V) :
    R - 4*π*η*r*(r*q^2*J - (1-3*r^2)*e) = π*(E - 4*η*D) := by
  rw [central, source, area]
  linear_combination 4*π*η * (mismatch patch clock mass)

/-- Sufficient separate tests, at any radius where both are established. -/
theorem strength {r q J e m D W V R E η : ℝ} (hη : 0 < η)
    (patch : q^2 = 1-r^2) (clock : D = r^2*(q^2*J + 2*r*e))
    (mass : m = r*q^2*e) (source : W = π*E) (area : V = 4*π*m)
    (central : R = W - η*V) (zero : R = 0)
    (agreement : r*q^2*J = (1-3*r^2)*e) :
    D = E/(4*η) := by
  have h := balance patch clock mass source area central
  rw [zero, agreement, sub_self, mul_zero, sub_zero, eq_comm, mul_eq_zero,
    or_iff_right Real.pi_ne_zero, sub_eq_zero] at h
  rw [eq_div_iff (by positivity : 4*η ≠ 0), h, mul_comm]

end ReciprocalSeam.ClockBalance
