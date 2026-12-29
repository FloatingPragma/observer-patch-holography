import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.SignedPassage

/-- Which side of the calibrated ring contains each end of a paid contact.
The contacted cross-boundary *recipient* has gain ±g. Transfers to catchers on
the same side cancel in the sum even if that catcher has a different gain. -/
inductive Contact
  | stays | posToNeg | negToPos
  deriving DecidableEq

def crossings : List Contact → Nat
  | [] => 0
  | .stays :: tail => crossings tail
  | .posToNeg :: tail => crossings tail + 1
  | .negToPos :: tail => crossings tail + 1

/-- Change at the positive half: a debit subtracts the destination's gain,
and a receipt adds its own gain. -/
def change (g : ℝ) : List Contact → ℝ
  | [] => 0
  | .stays :: tail => change g tail
  | .posToNeg :: tail => change g tail - (-g)
  | .negToPos :: tail => change g tail + g

theorem tally (g : ℝ) (xs : List Contact) :
    change g xs = (crossings xs : ℝ) * g := by
  induction xs with
  | nil => simp [change, crossings]
  | cons s tail ih =>
    cases s <;> simp [change, crossings, ih, add_mul]

/-- A negative source initially gives zero to the positive half. It can
never leave its entire negative reading on that side alone. -/
theorem negative_source {g : ℝ} (hg : 0 < g) (xs : List Contact) :
    change g xs ≠ -g := by
  rw [tally]
  have h := mul_nonneg (Nat.cast_nonneg (crossings xs) : 0 ≤ (crossings xs : ℝ))
    (le_of_lt hg)
  linarith

/-- At a station whose three possible payees have equal gain, the door
offset is fixed. An extra unit relative to the blank reads its local gain. -/
theorem one_receiver (gain stock bias : ℝ) :
    ((stock + 1) * gain + bias) - (stock * gain + bias) = gain := by
  rw [add_mul, one_mul]
  linarith

end OPH.SignedPassage
