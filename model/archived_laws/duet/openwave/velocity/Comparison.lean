import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

namespace OPH.Duet.Velocity

/-! Two finite implications used in the Duet comparisons. A holder changes
on the outward crossing. Prices are counted in spare halves per endpoint.
The common contact bill is carried in whole units, half of it per end. -/

theorem reverse_bill (e f d : ℤ) (unit : f^2 = 1) :
    (e + d)^2 - (e + f + d)^2 = -(1 + 2*e*f) - 2*f*d := by
  linear_combination -unit

theorem return_refused (a b C r D₀ D₁ : ℤ) :
    min (b-C+D₀) (a-C+D₁) < -C+r ↔ min (b+D₀) (a+D₁) < r := by
  rw [min_lt_iff, min_lt_iff]
  constructor <;> intro h <;> rcases h with h | h
  · left; linarith
  · right; linarith
  · left; linarith
  · right; linarith

theorem paid_intact (a b C s D₀ D₁ : ℤ)
    (hC : 0 ≤ C) (hs : 0 ≤ s)
    (left : 0 ≤ b-C+D₀) (right : 0 ≤ a-C+D₁) :
    ¬ min (b+D₀) (a+D₁) < -2*s := by
  apply not_lt.mpr
  exact le_min (by linarith) (by linarith)

/-- The two detector settings give both components of the interference
term. The equations below subtract the population contributions.
An arbitrary common complex factor x + i y may multiply the clock phasor. -/
theorem two_settings (u v w z L c s x y f g : ℝ)
    (unit : c^2 + s^2 = 1)
    (first : f = L * (u*(c*x-s*y) + v*(s*x+c*y)))
    (second : g = L * (w*(c*x-s*y) + z*(s*x+c*y))) :
    c*(z*f-v*g) + s*(u*g-w*f) = (u*z-v*w)*L*x ∧
    c*(u*g-w*f) - s*(z*f-v*g) = (u*z-v*w)*L*y := by
  rw [first, second]
  constructor
  · linear_combination (u*z-v*w)*L*x * unit
  · linear_combination (u*z-v*w)*L*y * unit

/-- A loss in one set of histories cannot be compensated by gaining
visibility on another if the hidden factor lies in the unit disk. -/
theorem deficit (x y L : ℝ) (weight : 0 ≤ L) (disk : x^2 + y^2 ≤ 1) :
    L * ((1-x)^2 + y^2) ≤ 2 * (L - L*x) := by
  have h := mul_le_mul_of_nonneg_left disk weight
  linarith

theorem exact_visibility (x y L : ℝ) (weight : 0 < L)
    (disk : x^2+y^2 ≤ 1) (equal : L*x = L) : x = 1 ∧ y = 0 := by
  have hx : x = 1 := mul_left_cancel₀ weight.ne' (by simpa using equal : L*x = L*1)
  rw [hx] at disk
  exact ⟨hx, by nlinarith [sq_nonneg y]⟩

assert_no_sorry reverse_bill
assert_no_sorry return_refused
assert_no_sorry paid_intact
assert_no_sorry two_settings
assert_no_sorry deficit
assert_no_sorry exact_visibility

end OPH.Duet.Velocity
