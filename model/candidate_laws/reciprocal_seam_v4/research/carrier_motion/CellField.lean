import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.CellField

variable {R : Type} [CommRing R]

/-- Contract the six oriented Gauss readings against the upper layer.
The fourth upper site is the visitor's departure site. -/
theorem layer (a b c d e f : R) :
    (b - a) + (d - c) + (-e) + (1 - f) =
      1 - a + b - c + d - e - f := by ring

/-- For a binary occupation the signed displacement squared is the
indicator that the two occupations disagree. -/
theorem change (x y : R) (hx : x*x=x) (hy : y*y=y) :
    (y-x)^2 = x*(1-y)+(1-x)*y := by
  calc
    _ = y*y + x*x - 2*x*y := by ring
    _ = _ := by rw [hx, hy]; ring

/-- First two writes from 7. The transition through 3 makes the two
unit-step squared-range calibrations distinguishable. -/
theorem split (p r : R) :
    (p*(1-p)+3*p^2)-(p*(1-p)+(2+2*r)*p^2)=(1-2*r)*p^2 := by ring

/-- An independently calibrated range with nonzero denominator fixes
the height coefficient uniquely. -/
theorem unique_height {S : Type} [CommRing S] [IsDomain S]
    (h k c u : S) (gap : u ≠ c)
    (same : (1-h)*c + h*u = (1-k)*c + k*u) : h = k := by
  have hz : (h-k)*(u-c)=0 := by
    calc
      _ = ((1-h)*c + h*u) - ((1-k)*c + k*u) := by ring
      _ = 0 := sub_eq_zero.mpr same
  exact sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_right (sub_ne_zero.mpr gap))

assert_no_sorry layer
assert_no_sorry change
assert_no_sorry split
assert_no_sorry unique_height

end ReciprocalSeamV4.CellField
