import Mathlib.Data.Int.Basic
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Integer record multiplicities. Unknown exchange coefficients on one
compatible pair and one incompatible entry. The minimum is in the class
specified here, not a claim that OPH selects that class. -/
namespace Crossing.Hinge

theorem swapped (a b c d : ℤ)
    (exchange : ∀ x y : ℤ, a*y + b*x = c*x + d*y) :
    a=d ∧ b=c := by
  have h := exchange 1 0
  have k := exchange 0 1
  constructor <;> linarith

theorem opposite (a b d x y : ℤ) (undo : a^2-b^2=d^2) :
    a*(a*x+b*y)-b*(b*x+a*y)=d*(d*x) := by
  calc
    _ = (a^2-b^2)*x := by ring
    _ = _ := by rw [undo]; ring

theorem shortest (a b d : ℤ)
    (transfers : 0<b) (retains : b<a) (keeps : 0<d)
    (undo : a^2-b^2=d^2) (small : d≤3) :
    a=5 ∧ b=4 ∧ d=3 := by
  have gap : 0 ≤ a-b-1 := by omega
  have limit : a ≤ 5 := by
    nlinarith [mul_nonneg gap (show 0 ≤ a+b-1 by omega),
      mul_nonneg (show 0≤3-d by omega) (show 0≤3+d by omega)]
  have lo : 2≤a := by omega
  interval_cases a <;> interval_cases b <;> interval_cases d <;> norm_num at *

theorem decisive (a b d : ℤ) (transfers : 0<b)
    (keeps : 0<a) (vanish : a^2-b^2=0) (erase : d^2=0) :
    a=b ∧ d=0 := by
  have e : (a-b)*(a+b)=0 := by nlinarith
  have same := (mul_eq_zero.mp e).resolve_right (show a+b≠0 by omega)
  constructor
  · omega
  · by_contra hd
    nlinarith [sq_pos_of_ne_zero hd]

theorem other : (5:ℤ)^2-3^2=4^2 := by norm_num

#print axioms swapped
#print axioms opposite
#print axioms shortest
#print axioms decisive
#print axioms other
end Crossing.Hinge
