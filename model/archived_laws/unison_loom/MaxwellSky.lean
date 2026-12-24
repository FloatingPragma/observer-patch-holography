import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Util.AssertNoSorry

/-! Algebra used in MAXWELL.md. The ray representation, its calibration
and the detector model remain assumptions. -/
namespace Loom.MaxwellSky

-- First component of -n cross (n cross e) = e. Cycle the coordinates
-- for the other two components. The same identity applies to slopes.
theorem curl (x y z a b c : ℝ) (unit : x^2+y^2+z^2=1)
    (tangent : x*a+y*b+z*c=0) :
    -(y*(x*b-y*a)-z*(z*a-x*c))=a := by
  linear_combination a * unit - x * tangent

theorem transverse (x y z a b c : ℝ) :
    x*(y*c-z*b)+y*(z*a-x*c)+z*(x*b-y*a)=0 := by
  ring

-- The only constant translation direction whose action on every
-- recorded mean vanishes is zero, given a strict lower form bound.
theorem missing {I : Type} [Fintype I] (f g h j : I → ℝ) (m : ℝ) (hm : 0 < m)
    (lower : ∀ u x y z : ℝ, m*(u^2+x^2+y^2+z^2) ≤
      ∑ i, (u*f i+x*g i+y*h i+z*j i)^2)
    {u x y z : ℝ} (zero : ∀ i, u*f i+x*g i+y*h i+z*j i=0) :
    u=0 ∧ x=0 ∧ y=0 ∧ z=0 := by
  have bound := lower u x y z
  simp [zero] at bound
  have hle : u^2+x^2+y^2+z^2 ≤ 0 := by
    by_contra! hp
    exact (not_lt.mpr bound) (mul_pos hm hp)
  have hh : u^2+x^2+y^2+z^2 = 0 := by
    exact le_antisymm hle (by positivity)
  exact ⟨by nlinarith [sq_nonneg x, sq_nonneg y, sq_nonneg z],
    by nlinarith [sq_nonneg u, sq_nonneg y, sq_nonneg z],
    by nlinarith [sq_nonneg x, sq_nonneg u, sq_nonneg z],
    by nlinarith [sq_nonneg x, sq_nonneg y, sq_nonneg u]⟩

-- Eigenvalues of the six-row covariance occur twice each.
theorem weights (u r : ℝ) :
    let a := 2*u^2/3+4*r^2/15
    let b := 2*u*r/3
    let d := 2*u^2/3+2*r^2/15
    let m := 2*u^2/3+2*r^2/9
    a+b+(a-b)+d=3*m ∧ a+b≤2*m ∧ a-b≤2*m ∧ d≤2*m := by
  dsimp
  exact ⟨by ring, by nlinarith [sq_nonneg (2*u-r), sq_nonneg r],
    by nlinarith [sq_nonneg (2*u+r), sq_nonneg r],
    by nlinarith [sq_nonneg u, sq_nonneg r]⟩

-- Domain of the entire past cone available at a given prefix.
theorem cone (t r v : ℝ) (hr : 0 ≤ r) (inside : 2*r ≤ t)
    (lo : -1 ≤ v) (hi : v ≤ 1) :
    0 ≤ t-r-r*v ∧ t-r-r*v ≤ t := by
  constructor <;> nlinarith

assert_no_sorry curl
assert_no_sorry transverse
assert_no_sorry missing
assert_no_sorry weights
assert_no_sorry cone

end Loom.MaxwellSky
