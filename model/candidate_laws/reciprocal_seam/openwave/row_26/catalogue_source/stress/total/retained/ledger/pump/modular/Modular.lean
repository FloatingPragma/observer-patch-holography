import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! Quadrature means and the fixed blank score. Averages are over the
three drive pairs and both signs, with the displacement sign hidden. -/
namespace ReciprocalSeam.ConfinedScore
set_option autoImplicit false

noncomputable def spread (a b : ℝ) :=
  (-228*a-228*b)^2/10 + 9*(228*a-228*b)^2/20 + 9*(-532*a-76*b)^2/20

theorem isotropic (a b : ℝ) :
    spread a b = 216 * 722 * (a^2 + b^2/5) := by
  unfold spread
  ring

theorem rotate (a b : ℝ) :
    spread ((2*a-b)/3) ((5*a+2*b)/3) = spread a b := by
  rw [isotropic, isotropic]
  ring

/-- sigma is the square root of five. The variance of a P + b Y
on an unoccupied copy is fixed by the calibrated c5 blank. -/
theorem normalized (a b sigma s : ℝ) (ho : sigma^2 = 5)
    (hs : 0 < s) (hb : s*sigma = 108*(5*a^2+b^2)) :
    spread a b / (2*s) = 722/sigma := by
  have hp : sigma ≠ 0 := by intro he; rw [he] at ho; norm_num at ho
  rw [isotropic]
  field_simp
  linear_combination -2*sigma*hb + 2*s*ho

/-- Two detectors on disjoint copies need not evaluate incompatible
quadratures on one system. The same price is recovered from either. -/
theorem energy (p y : ℝ) (hh : p^2 + 5*y^2 = 432*722) :
    ((2*p+5*y)/3)^2+5*((2*y-p)/3)^2 = 432*722 := by
  rw [← hh]
  ring

/-- If the true scores grow by at least a factor two, but both readings
remain within e of one common q, either measurement needs a tolerance. -/
theorem two_apertures (a b x y q e d : ℝ) (hg : 2*a ≤ b)
    (hx : |x-q| ≤ e) (hy : |y-q| ≤ e)
    (ha : |x-a| ≤ d) (hb : |y-b| ≤ d) :
    q/3 ≤ d+e := by
  linarith [(abs_le.mp hx).1, (abs_le.mp hy).2, (abs_le.mp ha).2, (abs_le.mp hb).1]

/-- Every split of the mixed term between the contacts and faces
gives positive contributions on this particular source. -/
theorem allocations (t e b : ℝ) (hl : 0 ≤ t) (hu : t ≤ 1)
    (he : e = (6498/5)*(1-t/3)/36)
    (hb : b = (6498/5)*(4+2*t)/36) :
    0 < e ∧ 0 < b ∧ 12*e + 2*b = 722 := by
  constructor
  · linarith
  constructor <;> linarith

/-- On three enclosing balls the compact-kernel law is A*R+B/R,
including signed changes and an arbitrary spatial second moment. -/
theorem signed_cuts (a b q e : ℝ)
    (h1 : |q-(a+b)| ≤ e)
    (h2 : |q-(2*a+b/2)| ≤ e)
    (h4 : |q-(4*a+b/4)| ≤ e) : q / 9 ≤ e := by
  linarith [(abs_le.mp h1).1, (abs_le.mp h2).2, (abs_le.mp h4).1]

assert_no_sorry signed_cuts
assert_no_sorry allocations
assert_no_sorry isotropic
assert_no_sorry rotate
assert_no_sorry normalized
assert_no_sorry energy
assert_no_sorry two_apertures
end ReciprocalSeam.ConfinedScore
