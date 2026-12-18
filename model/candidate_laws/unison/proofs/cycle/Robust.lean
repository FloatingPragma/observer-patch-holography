import Mathlib.Util.AssertNoSorry
import Lean.Elab.Tactic.Omega

/-! The echo quotient with the largest guaranteed component error radius
on the integral strip. The upper bound uses a separate rational covering. -/

namespace Proofs.Robust

def left (a b c : Int) := 12*a+b-13*c
def right (a b d : Int) := 4*a+9*b-13*d
def middle (a b c d : Int) := 26*b-left a b c-right a b d
def gap (i k : Int) := (3*(i-k)+5)%8-5

theorem inverse (a b c d : Int) (lower : -5 ≤ c-d) (upper : c-d ≤ 2) :
    let i := left a b c
    let j := middle a b c d
    let k := right a b d
    let b' := (i+j+k)/26
    let a' := b'+(i-k+13*gap i k)/8
    let c' := (12*a'+b'-i)/13
    b' = b ∧ a' = a ∧ c' = c ∧ c'-gap i k = d := by
  simp only [middle, left, right, gap]
  omega

theorem separation (a b c d : Int)
    (h₁ : -3 ≤ left a b c) (h₂ : left a b c ≤ 3)
    (h₃ : -3 ≤ middle a b c d) (h₄ : middle a b c d ≤ 3)
    (h₅ : -3 ≤ right a b d) (h₆ : right a b d ≤ 3) :
    left a b c = 0 ∧ middle a b c d = 0 ∧ right a b d = 0 := by
  have p : 3*d-c-2*b=0 := by
    unfold left at h₁ h₂
    unfold right at h₅ h₆
    have h : -12 ≤ 13*(3*d-c-2*b) ∧ 13*(3*d-c-2*b) ≤ 12 := by omega
    clear h₁ h₂ h₃ h₄ h₅ h₆
    omega
  have n : left a b c = 3*right a b d := by unfold left right; omega
  unfold middle at *
  omega

theorem tight :
    left 1 0 1 = -1 ∧ middle 1 0 1 0 = -3 ∧ right 1 0 0 = 4 := by decide

theorem wider :
    left 0 0 0 = left 13 0 12 ∧ right 0 0 6 = right 13 0 10 ∧
    middle 0 0 0 6 = middle 13 0 12 10 := by decide

assert_no_sorry inverse
assert_no_sorry separation
assert_no_sorry tight
assert_no_sorry wider
end Proofs.Robust
