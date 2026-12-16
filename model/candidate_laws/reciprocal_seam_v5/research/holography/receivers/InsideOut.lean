import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Each receiver keeps one first-receipt count and three differences.
The sign of the extremal coordinate is fixed once for that receiver. -/
namespace ReciprocalSeamV5.InsideOut

abbrev Four := Fin 4 → ℝ
abbrev Space := Fin 3 → ℝ

def position (x : Four) : Space := fun i => x i.succ - x 0

def up (v : Space) := max 0 (max (v 0) (max (v 1) (v 2)))
def down (v : Space) := min 0 (min (v 0) (min (v 1) (v 2)))
noncomputable def radius (v : Space) := (up v - down v) / 2

def top (x : Four) := x 0 + up (position x)
def low (x : Four) := x 0 + down (position x)

def pack (t : ℝ) (v : Space) : Four := ![t,t+v 0,t+v 1,t+v 2]

def recover (side : Bool) (r : ℝ) (v : Space) : Four :=
  pack (if side then r - up v else -r - down v) v

def read (side : Bool) (r : ℝ) (x : Four) : Prop :=
  (if side then top x = r else low x = -r) ∧ top x ≤ r ∧ -r ≤ low x

theorem pack_read (t : ℝ) (v : Space) : position (pack t v) = v := by
  funext i
  fin_cases i <;> simp [position,pack]

theorem pack_back (x : Four) : pack (x 0) (position x) = x := by
  funext i
  fin_cases i <;> simp [position,pack]

theorem decode_position (side : Bool) (r : ℝ) (v : Space) :
    position (recover side r v) = v := pack_read _ _

theorem recover_read {side : Bool} {r : ℝ} {x : Four} (h : read side r x) :
    recover side r (position x) = x := by
  have k := h.1
  unfold recover
  have e : (if side then r - up (position x) else -r - down (position x)) = x 0 := by
    cases side <;> simp [top,low] at k ⊢ <;> linarith
  rw [e,pack_back]

theorem ball (side : Bool) (r : ℝ) (v : Space) :
    read side r (recover side r v) ↔ radius v ≤ r := by
  unfold read top low radius
  rw [decode_position]
  cases side <;> simp only [recover,pack,Matrix.cons_val_zero,Bool.false_eq_true,
    if_false, if_true] <;> constructor
  · rintro ⟨_,h,_⟩
    linarith
  · intro h
    exact ⟨by linarith,by linarith,by linarith⟩
  · rintro ⟨_,_,h⟩
    linarith
  · intro h
    exact ⟨by linarith,by linarith,by linarith⟩

theorem nested (side : Bool) (r s : ℝ) (v : Space) (h : r ≤ s)
    (a : read side r (recover side r v)) : read side s (recover side s v) :=
  (ball side s v).mpr (le_trans ((ball side r v).mp a) h)

theorem unique {side : Bool} {r : ℝ} {x y : Four} (hx : read side r x)
    (hy : read side r y) (he : position x = position y) : x = y := by
  exact (recover_read hx).symm.trans ((congrArg (recover side r) he).trans (recover_read hy))

def move (a b : Four) (v : Space) : Space := v + position a - position b

theorem translated (x a b : Four) :
    move a b (position (x-a)) = position (x-b) := by
  funext i
  simp [move,position]
  ring

theorem consistent (a b c : Four) (v : Space) :
    move b c (move a b v) = move a c v := by
  unfold move
  rw [sub_add_cancel]

assert_no_sorry recover_read
assert_no_sorry ball
assert_no_sorry nested
assert_no_sorry unique
assert_no_sorry translated
assert_no_sorry consistent
end ReciprocalSeamV5.InsideOut
