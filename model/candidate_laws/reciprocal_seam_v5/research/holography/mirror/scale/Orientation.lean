import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Optical tests of the two-arm clock. The comparison is conditional on
the calibrated separated-point law and the stated repeated marks. -/

set_option autoImplicit false

namespace ReciprocalSeamV5.MirrorScale

/-- Reciprocal magnitudes at the six pairs of two arms on two dates.
Factors a through d represent arbitrary positive event gains. -/
theorem cancel (a b c d s t u v : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (hs : 0 < s) (ht : 0 < t) :
    ((a*c*u)*(b*d*v))/((a*b*s)*(c*d*t)) = (u*v)/(s*t) := by
  field_simp

/-- The clock rate ratio x between adjacent conformal intervals is
positive. Its comparison with one is fixed by the fourth powers u,v
of the observed two-arm comparisons even at unknown relative epoch.
s and t are the strictly spacelike squared separations in optical units. -/
theorem orient (u v x s t m : ℝ)
    (hu : 0 < u) (hx : 0 < x) (hs : 0 < s) (ht : 0 < t)
    (hm : 0 ≤ m) (rel : t - s = m * (1 - x^4))
    (clock : v*t = u*s*x^4) :
    (x < 1 → v < u) ∧ (x = 1 → v = u) ∧ (x > 1 → v > u) := by
  have pos : 0 < u*s := mul_pos hu hs
  refine ⟨?_, ?_, ?_⟩
  · intro inc
    have k : x^4 < 1 := pow_lt_one₀ hx.le inc (by decide)
    have le : s ≤ t := by linarith [mul_nonneg hm (sub_nonneg.mpr k.le)]
    apply lt_of_mul_lt_mul_right _ ht.le
    linarith [mul_lt_mul_of_pos_left k pos, mul_le_mul_of_nonneg_left le hu.le]
  · intro e
    subst x
    have et : t = s := by simpa using sub_eq_zero.mp (by simpa using rel : t - s = 0)
    apply mul_right_cancel₀ ht.ne'
    simpa [et] using clock
  · intro dec
    have k : 1 < x^4 := one_lt_pow₀ dec (by decide)
    have le : t ≤ s := by linarith [mul_nonpos_of_nonneg_of_nonpos hm (sub_nonpos.mpr k.le)]
    apply lt_of_mul_lt_mul_right _ ht.le
    linarith [mul_lt_mul_of_pos_left k pos, mul_le_mul_of_nonneg_left le hu.le]

/-- For two candidate squared distances and one offset, the observed
cross quotient Y fixes the offset fraction unless its divisor vanishes. -/
theorem offset (Y m x : ℝ) (read : Y*(1-m*x^4) = 1-m)
    (nz : 1-Y*x^4 ≠ 0) : m = (1-Y)/(1-Y*x^4) := by
  apply (eq_div_iff nz).2
  linarith

/-- Distinct proposed offsets would give a quadratic with three
distinct roots. Its constant term must therefore vanish. -/
theorem threeRoots (A B C x y z : ℝ)
    (xy : x ≠ y) (yz : y ≠ z) (xz : x ≠ z)
    (hx : A*x^2 + B*x + C = 0) (hy : A*y^2 + B*y + C = 0)
    (hz : A*z^2 + B*z + C = 0) : C = 0 := by
  have p : A*(x+y)+B = 0 := by
    apply (mul_eq_zero.mp (show (x-y)*(A*(x+y)+B) = 0 by linarith)).resolve_left
    exact sub_ne_zero.mpr xy
  have q : A*(y+z)+B = 0 := by
    apply (mul_eq_zero.mp (show (y-z)*(A*(y+z)+B) = 0 by linarith)).resolve_left
    exact sub_ne_zero.mpr yz
  have aa : A = 0 := by
    apply (mul_eq_zero.mp (show (x-z)*A = 0 by linarith)).resolve_left
    exact sub_ne_zero.mpr xz
  subst A
  have bb : B = 0 := by simpa using p
  simpa [bb] using hx

assert_no_sorry threeRoots
assert_no_sorry cancel
assert_no_sorry orient
assert_no_sorry offset

end ReciprocalSeamV5.MirrorScale
