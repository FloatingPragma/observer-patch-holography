import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Row02.Quiet

/-- Pairing a potential gradient with any link field uses only the
    measured charges at the five owners in the support. -/
def pairing (a b c d e : ℝ) := a - b - c - d - 2*e

noncomputable def change (q : ℝ) := (12 + 2*q)/36

theorem bill (l r : ℝ) :
    change (pairing (-3) 1 r l 1) = -(l+r)/18 := by
  unfold change pairing
  ring

theorem predict (g offset l r : ℝ) :
    let read := fun a b => g * change (pairing (-3) 1 b a 1) + offset
    read l r = read l 0 + read 0 r - read 0 0 := by
  dsimp [change, pairing]
  ring

/-- Common additive costs of lower, upper and colour cancel. The counts
    here are on the seven holders that exchange their readings. -/
theorem constant (l u c : ℝ) :
    (c + u + u + c + l + c + u) - (u + l + c + u + c + u + c) = 0 := by
  ring

assert_no_sorry bill
assert_no_sorry predict
assert_no_sorry constant
end ReciprocalSeam.Row02.Quiet
