import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.CutCarrier

/-- The eigenvectors (c,i*s), (s,-i*c) of (Y+Z) select the two
orientations. Here s=(r-1)c with r the positive square root of two. -/
theorem polar (c r s : ℝ) (root : r^2 = 2) (angle : s=(r-1)*c) :
    c+s=r*c ∧ c-s=r*s := by
  rw [angle]
  constructor
  · ring
  · linear_combination -c * root

/-- The signed frequency splitting at the band crossing has unit
magnitude, from the two-fold velocity equation. -/
theorem edge (a v : ℝ) (weight : a^2*(1+v)=2*v)
    (pos : 0≤a) (peak : v=1) : a=1 := by
  rw [peak] at weight
  nlinarith

/-- The local spectral edge fixes the product normalization. -/
theorem normal (r q : ℝ) (hr : r ≠ 0) (hq : q ≠ 0) :
    q^2*(1/(r*q))*(r/q)=1 := by
  field_simp

/-- At total detuning p the two assignments of the detuning x
give the same radius and opposite projected displacements. -/
theorem split (p x : ℝ) (left : 0≤x) (right : x≤p) :
    x+(p-x)=p ∧ -(x-(p-x))=(p-x)-x ∧
    -p≤x-(p-x) ∧ x-(p-x)≤p := by
  constructor
  · ring
  constructor
  · ring
  constructor <;> linarith

/-- A constant density on the frequency split gives a constant
angular density. The coordinates are related by u=2x/p-1. -/
theorem uniform (p a b : ℝ) (hp : p ≠ 0) :
    ((2*b/p-1)-(2*a/p-1))/2=(b-a)/p := by
  field_simp
  ring

assert_no_sorry polar
assert_no_sorry edge
assert_no_sorry normal
assert_no_sorry split
assert_no_sorry uniform
end ReciprocalSeamV4.CutCarrier
