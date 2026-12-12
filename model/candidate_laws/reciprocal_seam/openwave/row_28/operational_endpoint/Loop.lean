import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace LoopResponse

/-- After the connected incidence equation the only unknown is a
constant offset. The total curl of the witness is zero. -/
theorem projection {weight mean square shift answer : ℝ}
    (flux : mean + shift*weight = 0)
    (test : answer = square + shift*mean) :
    weight*(square-answer) = mean^2 := by
  linear_combination -weight*test - mean*flux

/-- Adding a test vector z can only reduce the residual norm. The
witness on the left is obtained from the local moment table. -/
theorem lower {linear quadratic inverse err : ℝ}
    (residual : err = inverse - 2*linear + quadratic) (nonneg : 0 ≤ err) :
    2*linear-quadratic ≤ inverse := by
  linarith

/-- In the unit loop test a strict response lower bound implies an
area lower bound independently of the rest of the chart. -/
theorem area_lower {weight mean square answer floor : ℝ}
    (hw : 0 < weight) (projection : weight*(square-answer)=mean^2)
    (bound : floor ≤ answer) :
    mean^2 ≤ weight*(square-floor) := by
  nlinarith

/-- A calibrated shell clock, rather than the identification of a
particular field Hamiltonian with a physical Laplacian, can test the
fixed screen. The launch indicator has area a in the carrier units,
the shell has proper area unit*a. -/
theorem physical {a weight answer unit horizon q : ℝ}
    (ha : 0 < a) (hw : 0 < weight) (huv : unit ≠ 0)
    (projection : weight*(a-answer)=a^2)
    (static : unit*a=horizon*(1-q^2)) :
    horizon=unit*weight ↔ answer=a*q^2 := by
  constructor
  · intro eq
    rw [eq] at static
    have hs := mul_left_cancel₀ huv (show unit*a=unit*(weight*(1-q^2)) by linarith)
    apply mul_left_cancel₀ hw.ne'
    linear_combination -projection - a*hs
  · intro eq
    apply mul_left_cancel₀ (pow_ne_zero 2 ha.ne')
    rw [eq] at projection
    linear_combination -horizon*projection - weight*a*static

assert_no_sorry projection
assert_no_sorry lower
assert_no_sorry area_lower
assert_no_sorry physical
end LoopResponse
