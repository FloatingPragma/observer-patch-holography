import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.AfterRelease
set_option autoImplicit false

/-- Means at two independent fair strict openings. -/
theorem independent (x y : ℝ) :
    (0+0+0+x*y)/4=(x/2)*(y/2) := by ring

/-- A common change of incoming field shifts only the constant and
one-path terms. The interaction survives every such preparation. -/
theorem mixed (a b c d : ℝ) :
    a+(a+b+c+d)-(a+b)-(a+c)=d := by ring

/-- If both endpoint bills vanish, at least one single blocker
must pay half the interaction. -/
theorem unavoidable (x y u v d : ℝ) (h : x+y-u-v=d)
    (hx : x=0) (hy : y=0) : u ≤ -d/2 ∨ v ≤ -d/2 := by
  by_contra! bad
  linarith [bad.1,bad.2]

/-- Randomly release just one path. Arbitrary two independent bills
give a zero cross difference without an exterior approximation. -/
theorem alternate (x y u v : ℝ) :
    (x+u)/2+(y+v)/2-(x+v)/2-(y+u)/2=0 := by ring

/-- A calibration of the endpoints and one residual achieves equal
expected bills everywhere if the mixed term vanishes. -/
theorem balance (x y u v : ℝ) (h : x+y-u-v=0)
    (hx : x=0) (hy : y=0) (hu : u=v) : u=0 ∧ v=0 := by
  constructor <;> linarith

/-- The difference between billed work before and after is linear
in the initial field. A floor and its successor suffice. -/
theorem fractionalTurn (n p a b : ℝ) :
    (1-p)*(a+n*b)+p*(a+(n+1)*b)=a+(n+p)*b := by ring

/-- One spectral error applied to the mixed and quadratic terms. -/
theorem margin (x y e : ℝ) (u : e ≤ 2/10^13)
    (a : |x| ≤ 360*e) (b : |y| ≤ 36*e) :
    |(x+y)/36|+1/10^14 ≤ 4/10^12 := by
  rcases abs_le.mp a with ⟨l,r⟩
  rcases abs_le.mp b with ⟨p,q⟩
  rw [← le_sub_iff_add_le, abs_le]
  constructor <;> linarith

assert_no_sorry independent
assert_no_sorry mixed
assert_no_sorry unavoidable
assert_no_sorry alternate
assert_no_sorry balance
assert_no_sorry fractionalTurn
assert_no_sorry margin
end ReciprocalSeam.AfterRelease
