import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.CutClock

/-- The interval coordinate x/(1-x) scales by a. -/
theorem interval (a x y : ℝ) (ray : y * (1-x)=a*x*(1-y)) :
    y*(1+(a-1)*x)=a*x := by
  linear_combination ray

/-- The outer interval has twice the width. No singular factors
are needed in this implication from the two cross-products. -/
theorem nested (x y z a b c : ℝ) (inner : y*(1+(a-1)*x)=a*x)
    (outer : z*(2+(b-1)*y)=2*b*y) (order : a+c=2) (scale : a*b=c) :
    z=c*x := by
  have h : 2*(z-c*x)=0 := by
    linear_combination (1+(a-1)*x)*outer - (z*(b-1)-2*b)*inner
      - x*z*order + x*(2-z)*scale
  linarith

/-- The first and half-second timing moments share an unknown gain.
An independent idle measurement cancels it. -/
theorem marker (a b t h g c : ℝ) (ra : a ≠ 0) (rb : b ≠ 0)
    (pos : g ≠ 0) (step : c ≠ 0)
    (first : t=g*c*a) (second : h=g*c^2*b) :
    (h/t)/(b/a)=c := by
  rw [first,second]
  field_simp

/-- A single interval cannot give a uniform nontrivial contraction
on a positive mark. -/
theorem one (x c : ℝ) (p : 0 < x) (q : 0 < c) (r : c < 1) :
    (c*x)*(1+(c-1)*x) < c*x := by
  have h := mul_pos (mul_pos q p) (mul_pos (sub_pos.mpr r) p)
  linarith

/-- The two rays meet after translating the centre by b.
The equality applies separately to each spatial component. -/
theorem centre (m n x y b : ℝ) (shared : b*(m-n)=n*x-m*y) :
    m*(y+b)=n*(x+b) := by
  linear_combination shared

assert_no_sorry interval
assert_no_sorry nested
assert_no_sorry marker
assert_no_sorry one
assert_no_sorry centre
end ReciprocalSeamV4.CutClock
