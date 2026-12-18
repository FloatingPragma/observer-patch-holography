import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Data.Real.Basic
import Mathlib.Util.AssertNoSorry

/-! Conditional geometry of Spindle's two loop readings. The physical
metric interpretation, localized free inputs and detector tests are separate. -/
namespace Spindle.Spacing

/-- Heron's formula in squared sides gives the equilateral area inequality. -/
theorem area_gap {x y z a : ℝ}
    (heron : 16*a^2 = 2*(x*y+y*z+z*x) - x^2-y^2-z^2) :
    (x+y+z)^2 - 48*a^2 = 2*((x-y)^2+(y-z)^2+(z-x)^2) := by
  linear_combination -3*heron

/-- Averaging the common edge ratio without weights gives the lower
bound. Weighting by squared edge lengths gives the upper bound. -/
theorem rigidity {r target count total : ℝ} (hc : 0 < count) (ht : 0 < total)
    (raw : target*count ≤ r*count) (weighted : r*total ≤ target*total) :
    r = target := by
  nlinarith

/-- Multiply the measured coefficients and eliminate the common weight.
Here m is the action weight, P the optical period and L the centre spacing. -/
theorem scale {b d m P L a r : ℝ} (ha : 0 < a) (hm : 0 < m)
    (kick : b*a = m*P) (drift : d*m = P*r) (area : 2*a = 9*r*L^2) :
    9*(b*d)*L^2 = 2*P^2 := by
  have h : b*d*a = P^2*r := by
    apply mul_right_cancel₀ hm.ne'
    linear_combination d*m*kick + m*P*drift
  have hr : r ≠ 0 := by
    intro g
    rw [g] at area
    linarith
  apply mul_right_cancel₀ hr
  linear_combination 2*h - b*d*area

/-- The comparison of two localized records needs a combined optical
budget 2P. The lower bound is squared gap g in units of L. -/
theorem two_receipts {g L P p D : ℝ} (hp : 0 < p) (ht : 0 < P)
    (dist : 0 ≤ D) (gap : g*L^2 ≤ D^2) (reach : D ≤ 2*P)
    (scale_eq : 9*p*L^2 = 2*P^2) : g ≤ 18*p := by
  have bound : g*L^2 ≤ 4*P^2 := by nlinarith
  have h := mul_le_mul_of_nonneg_left bound hp.le
  apply le_of_mul_le_mul_right _ (show 0 < 2*P^2 by positivity)
  linear_combination 9*h - g*scale_eq

/-- The weak-field update has determinant one and trace 2-pλ.
A stable real mode requires trace at least -2. -/
theorem wide {p lam : ℝ} (rayleigh : 8 < lam) (stable : -2 ≤ 2-p*lam)
    (receipts : 9 ≤ 18*p) : False := by
  nlinarith

/-- A flat parent face with 16 homes and 18 internal contacts.
Squaring the summed perimeter inequality gives the input budget. -/
theorem fixed_contacts {L P p : ℝ} (hp : 0 < p) (ht : 0 < P)
    (scale_eq : 9*p*L^2 = 2*P^2) (budget : 3*(18*L)^2 ≤ (16*P)^2) :
    27 ≤ 32*p := by
  have h := mul_le_mul_of_nonneg_left budget hp.le
  apply le_of_mul_le_mul_right _ (show 0 < 8*P^2 by positivity)
  linear_combination h - 108*scale_eq

assert_no_sorry area_gap
assert_no_sorry rigidity
assert_no_sorry scale
assert_no_sorry two_receipts
assert_no_sorry wide
assert_no_sorry fixed_contacts
end Spindle.Spacing
