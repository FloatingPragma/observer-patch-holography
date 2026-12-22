import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Local fair work, predictable currents and response at fixed comparisons. -/
namespace Shuttle

/-- Sum of the gains over both spare choices, and twice their second moment.
The inputs in this finite identity are loads. -/
theorem kick : ∀ a b : Fin 3,
    let i := (a.val : ℤ)
    let j := (b.val : ℤ)
    let g := (i+j)/2 - i
    let h := (i+j+1)/2 - i
    g+h = j-i ∧ g*g+h*h = |i-j| := by decide

/-- With a fair choice, the priority is minus twelve times the
conditional expected electric cost if this pair were taken first.
C is the prior report used as a proxy for the opening field. -/
theorem priority (g h d C : ℝ) (mean : g+h = -d)
    (square : g*g+h*h = |d|) :
    -12 * (((2*C*g+g*g)/12 + (2*C*h+h*h)/12)/2) = d*C - |d|/2 := by
  linear_combination -C * mean - square / 2

/-- One step of the backward calculation of a signed current score.
r is the coefficient of the fresh centred gain. -/
theorem backwards (x y f u v w : ℝ) :
    let r := w+u-v
    w*f + u*(x+f) + v*(y-f) =
      (u-r/2)*x + (v+r/2)*y + r*(f-(y-x)/2) := by
  dsimp
  ring

/-- The first contact holds a double. Each other single will take
the spare if still offered. Exchanging the two visits changes the
recipient while conserving load. -/
def give (a b : ℕ) : ℕ × ℕ := ((a+b)/2, (a+b+1)/2)

def lastTwo (x a b : ℕ) : ℕ × ℕ × ℕ :=
  let first := give x a
  let second := give first.1 b
  (second.1,first.2,second.2)

theorem split :
    lastTwo 2 1 1 = (1,2,1) ∧
    (let r := lastTwo 2 1 1; (r.1,r.2.2,r.2.1)) = (1,1,2) := by decide

/-- Known orders alone determine different conditional means for a
double at x with singles a,b. Their other contacts have completed. -/
theorem order_gap (x a b : ℝ) (hx : 1 < x) (hab : a=b) (ha : a=1) :
    (x+a)/2 > ((x+b)/2 + a)/2 := by linarith

/-- A closed current can store positive energy. One step of the
cumulative own-transfer term for either time assignment. -/
theorem own (u f : ℝ) :
    (2*u*f+f^2)/12 = ((u+f)^2-u^2)/12 := by ring

/-- Subtract one allowed unit path on an oriented ring. If the
difference is a constant integer circulation and every gain has
magnitude at most one, there are just two possible currents. -/
theorem arcs (k : ℤ) (a : 1 + k ≤ 1) (b : -1 ≤ k) :
    k = 0 ∨ k = -1 := by omega

assert_no_sorry arcs
#print axioms arcs
assert_no_sorry kick
assert_no_sorry priority
assert_no_sorry backwards
assert_no_sorry split
assert_no_sorry order_gap
assert_no_sorry own
#print axioms kick
#print axioms priority
#print axioms backwards
#print axioms split
#print axioms order_gap
#print axioms own
end Shuttle
