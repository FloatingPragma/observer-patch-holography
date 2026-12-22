import Mathlib.Util.AssertNoSorry
import Lean.Elab.Tactic.Omega

/-! Projection to the echo basis in units of one twenty-second of
an endpoint visit. Integer lifts and the strip bound are premises. -/

namespace Proofs.Cycle

def left (a b c : Int) := 10*a+b-11*c
def right (a b d : Int) := 2*a+9*b-11*d
def middle (a b c d : Int) := 22*b-left a b c-right a b d
def gap (i k : Int) := (5*(i-k)+5)%8-5

theorem inverse (a b c d : Int) (lower : -5 ≤ c-d) (upper : c-d ≤ 2) :
    let i := left a b c
    let j := middle a b c d
    let k := right a b d
    let b' := (i+j+k)/22
    let a' := b'+(i-k+11*gap i k)/8
    let c' := (10*a'+b'-i)/11
    b' = b ∧ a' = a ∧ c' = c ∧ c'-gap i k = d := by
  simp only [middle, left, right, gap]
  omega

/-- Every two distinct codes differ by at least two integer units in
some component. No strip restriction is needed for code separation. -/
theorem separation (a b c d : Int)
    (h₁ : -1 ≤ left a b c) (h₂ : left a b c ≤ 1)
    (h₃ : -1 ≤ middle a b c d) (h₄ : middle a b c d ≤ 1)
    (h₅ : -1 ≤ right a b d) (h₆ : right a b d ≤ 1) :
    left a b c = 0 ∧ middle a b c d = 0 ∧ right a b d = 0 := by
  unfold middle at *
  unfold left right at *
  omega

/-- Widening the interval by one at the lower end already loses uniqueness. -/
theorem wider :
    left 0 0 0 = left 11 0 10 ∧ right 0 0 6 = right 11 0 8 ∧
    middle 0 0 0 6 = middle 11 0 10 8 := by decide

assert_no_sorry inverse
assert_no_sorry separation
assert_no_sorry wider
end Proofs.Cycle
