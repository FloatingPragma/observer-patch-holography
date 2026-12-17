import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RimWave

variable {R : Type} [CommRing R]

/-- Mirror-odd degree j has j real channels. The remainder is kept. -/
theorem tail (r : R) (n : ℕ) :
    (1-r)^2 * (∑ j ∈ Finset.range (n+1), (j : R)*r^j) =
      r-r^(n+1)*((n : R)+1-(n : R)*r) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, mul_add, ih, pow_succ r (n+1), Nat.cast_succ]
    ring

/-- Relation required to rewrite the spherical denominator as the Poisson
kernel, with squared radius times (1-r)^2 equal to r in width units. -/
theorem poisson (r x t : R) (h : x*(1-r)^2=r) :
    (1+2*x*(1-t))*(1-r)^2=1-2*r*t+r^2 := by
  calc
    _ = (1-r)^2+2*(1-t)*(x*(1-r)^2) := by ring
    _ = _ := by rw [h]; ring

/-- Change of the area parameter x=r/(1-r)^2.
All factors besides the difference are positive for 0<r,s<1. -/
theorem monotone (r s x y : R) (hr : x*(1-r)^2=r) (hs : y*(1-s)^2=s) :
    (y-x)*(1-s)^2*(1-r)^2 = (s-r)*(1-r*s) := by
  calc
    _ = (y*(1-s)^2)*(1-r)^2 - (x*(1-r)^2)*(1-s)^2 := by ring
    _ = _ := by rw [hr,hs]; ring

/-- The primitive for the changed shell density vanishes at both ends.
Here all changes are given after a common factor of one third. -/
theorem fixed_volume (b : R) :
    (1+b)*1^3-b*1^5-((1+b)*0^3-b*0^5)=1 := by ring

assert_no_sorry tail
assert_no_sorry poisson
assert_no_sorry monotone
assert_no_sorry fixed_volume

end ReciprocalSeamV4.RimWave
