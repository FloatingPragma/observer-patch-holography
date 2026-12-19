import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! One vacancy in the measured input past of 397. Each appointment
has an independent preference for the smaller endpoint. A vacancy
moves to the endpoint which does not receive the odd unit. -/
namespace Thread.Fork

def encounter (a b : Nat) (lower : Bool) : Nat × Nat :=
  let q := (a + b)/2
  if lower then (a+b-q,q) else (q,a+b-q)

/-- The preferences at 441–443, 440–443, 392–440, 392–395,
394–395, 394–397 in the recorded order. All other incoming
contacts in this past have two single inputs. -/
def hit (a b c d e f : Bool) (at441 at394 : Nat) : Bool :=
  let u := (encounter at441 1 a).2
  let v := (encounter 1 u b).1
  let w := (encounter 1 v c).1
  let x := (encounter w 1 d).2
  let y := (encounter at394 x e).1
  let z := encounter y 1 f
  y == 0 && z == (1,0)

theorem original (a b c d e f : Bool) :
    hit a b c d e f 0 1 ↔
      a = true ∧ b = false ∧ c = false ∧ d = true ∧ e = false ∧ f = true := by
  cases a <;> cases b <;> cases c <;> cases d <;>
    cases e <;> cases f <;> decide

theorem changed (g a b c d e f : Bool) :
    let p := encounter 1 0 g
    hit a b c d e f p.2 p.1 ↔
    (g = false ∧ e = false ∧ f = true) ∨ (g = true ∧ hit a b c d e f 0 1) := by
  cases g <;> cases a <;> cases b <;> cases c <;> cases d <;>
    cases e <;> cases f <;> decide

theorem fair : ((1:ℝ)/2)^6 = 1/64 ∧
    ((1:ℝ)/2)^3 + ((1:ℝ)/2)^7 = 17/128 := by norm_num

/-- If only one forecast can be given, the two complete-past
probabilities cannot both be matched to within this tolerance. -/
theorem indistinguishable (x : ℝ) :
    15/256 ≤ |x - 1/64| ∨ 15/256 ≤ |x - 17/128| := by
  rcases le_total x (19/256) with hx|hx
  · right
    linarith [neg_le_abs (x - 17/128)]
  · left
    linarith [le_abs_self (x - 1/64)]

assert_no_sorry original
assert_no_sorry changed
assert_no_sorry fair
assert_no_sorry indistinguishable
#print axioms original
#print axioms changed
#print axioms fair
#print axioms indistinguishable

end Thread.Fork
