import Mathlib.Algebra.Star.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A test of separate immediate bills for a pair of commuting controls.
No assumption that the field alone is a closed energy account. -/
namespace ReciprocalSeam.QLoad

variable {A : Type*} [Ring A] [StarRing A]

private theorem unaffected (u v x : A) (vu : star v * v = 1) (xv : x * v = v * x) :
    star (v * u) * x * (v * u) = star u * x * u := by
  rw [star_mul, mul_assoc _ x, ← mul_assoc x, xv, mul_assoc v x,
    mul_assoc (star u), ← mul_assoc (star v) v, vu, one_mul, mul_assoc]

/-- Each meter commutes with the opposite pulse. The two local meters may
be correlated and each may fail to commute with its own pulse. -/
theorem separate (u v x y : A) (hu : star u * u = 1) (hv : star v * v = 1)
    (uv : u * v = v * u) (xv : x * v = v * x) (yu : y * u = u * y) :
    star (u * v) * (x + y) * (u * v) = star u * x * u + star v * y * v := by
  rw [mul_add, add_mul, unaffected v u y hu yu, uv, unaffected u v x hv xv]

omit [StarRing A] in
theorem mixed_zero (f g : Bool → A) :
    (f true + g true) - (f true + g false) -
    (f false + g true) + (f false + g false) = 0 := by
  abel

/-- Two-write truncation with an assumed scalar integral remainder t.
The bounds on t hold for 0 ≤ x ≤ 1. -/
theorem two_write (x t : ℝ) (hx : 0 ≤ x) (hx1 : x ≤ 1)
    (lo : x^3 / 30 ≤ t) (hi : t ≤ 2*x^3 / 45) :
    let r := (x + 19*x^2/90) - (x + x^2/6 + t)
    0 ≤ r ∧ r ≤ 2*x/135 := by
  dsimp
  constructor
  · linarith only [hi, mul_nonneg (sq_nonneg x) (sub_nonneg.mpr hx1)]
  · linarith only [lo, mul_nonneg hx (sq_nonneg (3*x-2))]

assert_no_sorry separate
assert_no_sorry mixed_zero
assert_no_sorry two_write
end ReciprocalSeam.QLoad
