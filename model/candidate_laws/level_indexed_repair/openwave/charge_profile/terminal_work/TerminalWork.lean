import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.TerminalWork

/-- Two differences and the measured total recover three terminal yields.
    With one emitted unit these yields can be preparation fractions. -/
theorem yields (a b o n p q : ℝ) (total : a+b+o=n)
    (first : a-o=p) (second : b-o=q) :
    3*a=n+2*p-q ∧ 3*b=n+2*q-p ∧ 3*o=n-p-q := by
  constructor
  · linarith
  constructor <;> linarith

/-- After the next cyclic issue (A → O, O → B, B → A), a second emitted
    unit gives these contrasts on the same matched preparation distribution. -/
theorem two_issues (a b o : ℝ) :
    (a+b)-(o+a)=b-o ∧ (b+o)-(o+a)=(b-o)-(a-o) := by
  constructor <;> ring

/-- Neutral subtraction removes a separate instrumental offset on each meter.
    A common scalar source read with constant gains requires rank at most one. -/
theorem scalar_minor (x y neutral g h : ℝ) :
    (g*x-g*neutral)*(h*y-h*neutral) -
    (g*y-g*neutral)*(h*x-h*neutral) = 0 := by ring

/-- The observed orientation signs alone exclude zero determinant, with
    no dependence on the exact size of each independently bounded gain. -/
theorem positive_minor {x y u v : ℝ}
    (hx : x < 0) (hy : 0 < y) (hu : u < 0) (hv : v < 0) :
    0 < x*v-y*u := by
  have h₁ := mul_pos_of_neg_of_neg hx hv
  have h₂ := mul_neg_of_pos_of_neg hy hu
  linarith

end OPH.TerminalWork
