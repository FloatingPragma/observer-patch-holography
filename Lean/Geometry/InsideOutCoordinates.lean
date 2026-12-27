import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Inside-out coordinates: one count and three coordinates

Promoted from the archive (`model/archived_laws/unison/proofs/receivers/InsideOut.lean`, namespace
`Proofs.InsideOut`); the statements and proofs are the archived ones, with docstrings, the
corollary `occurs_iff` and the centre `position_self` added.

WHAT IS READ.  Codes in `ℝ⁴` (`Four`), coordinates numbered `0, 1, 2, 3`.  For the difference
`y = x - a` between the code of a home and the code of an observer, `position y` is the triple
`(y₁ - y₀, y₂ - y₀, y₃ - y₀)`; `up v` and `down v` are the largest and the smallest of
`0, v₀, v₁, v₂`, so that `top y = y₀ + up (position y)` is the largest and `low y` the smallest
coordinate of `y`; `radius v = (up v - down v) / 2`.  A count `r` reads `y` on the near side
(`read true r y`) when `top y = r` and `low y ≥ -r`, and on the far side (`read false r y`) when
`low y = -r` and `top y ≤ r`.

WHAT IS ASSUMED.  Nothing beyond these definitions: the theorem says what the counts of an
observer would carry if they were such maxima.  Whether the counts of a screen admit such codes is a
separate premise.

WHAT IS PROVED (Theorem "Inside-out coordinates" of the executable paper).
* (a) `recover_read`, `unique`: the count, the three coordinates and the side return the code.
* (b) `ball`, `occurs_iff`: the coordinates that occur at count `r` are exactly those with
  `radius v ≤ r`; `nested`: these sets grow with the count; `position_self`: the observer itself
  has coordinates `0`.
* (c) `translated`: for another observer the coordinates of every home move by the fixed shift
  `position a - position b`; `consistent`: shifts compose.

A count is a number of comparisons.  It is no time of any observer, and the coordinates are no
measured lengths.
-/

namespace OPH.InsideOut

/-- Codes: four real numbers. -/
abbrev Four := Fin 4 → ℝ
/-- Coordinate triples. -/
abbrev Space := Fin 3 → ℝ

/-- The three coordinates of a code: its last three entries minus the first. -/
def position (x : Four) : Space := fun i => x i.succ - x 0

/-- The largest of `0, v₀, v₁, v₂`. -/
def up (v : Space) := max 0 (max (v 0) (max (v 1) (v 2)))
/-- The smallest of `0, v₀, v₁, v₂`. -/
def down (v : Space) := min 0 (min (v 0) (min (v 1) (v 2)))
/-- The size `ρ(v) = (up v - down v) / 2` of a coordinate triple. -/
noncomputable def radius (v : Space) := (up v - down v) / 2

/-- The largest entry of a code. -/
def top (x : Four) := x 0 + up (position x)
/-- The smallest entry of a code. -/
def low (x : Four) := x 0 + down (position x)

/-- The code with first entry `t` and coordinates `v`. -/
def pack (t : ℝ) (v : Space) : Four := ![t, t + v 0, t + v 1, t + v 2]

/-- The code that the side, the count `r` and the coordinates `v` give back. -/
def recover (side : Bool) (r : ℝ) (v : Space) : Four :=
  pack (if side then r - up v else -r - down v) v

/-- The count `r` reads the code `x` on the near side (`side = true`: largest entry `r`, smallest at
least `-r`) or on the far side (`side = false`: smallest entry `-r`, largest at most `r`). -/
def read (side : Bool) (r : ℝ) (x : Four) : Prop :=
  (if side then top x = r else low x = -r) ∧ top x ≤ r ∧ -r ≤ low x

/-- Packing keeps the coordinates. -/
theorem pack_read (t : ℝ) (v : Space) : position (pack t v) = v := by
  funext i
  fin_cases i <;> simp [position, pack]

/-- A code is its first entry and its coordinates. -/
theorem pack_back (x : Four) : pack (x 0) (position x) = x := by
  funext i
  fin_cases i <;> simp [position, pack]

/-- The recovered code has the given coordinates. -/
theorem decode_position (side : Bool) (r : ℝ) (v : Space) :
    position (recover side r v) = v := pack_read _ _

/-- **(a) The count, the coordinates and the side return the code.** -/
theorem recover_read {side : Bool} {r : ℝ} {x : Four} (h : read side r x) :
    recover side r (position x) = x := by
  have k := h.1
  unfold recover
  have e : (if side then r - up (position x) else -r - down (position x)) = x 0 := by
    cases side <;> simp [top, low] at k ⊢ <;> linarith
  rw [e, pack_back]

/-- **(b) The ball.**  The recovered code is read at count `r` exactly when `radius v ≤ r`. -/
theorem ball (side : Bool) (r : ℝ) (v : Space) :
    read side r (recover side r v) ↔ radius v ≤ r := by
  unfold read top low radius
  rw [decode_position]
  cases side <;> simp only [recover, pack, Matrix.cons_val_zero, Bool.false_eq_true,
    if_false, if_true] <;> constructor
  · rintro ⟨_, h, _⟩
    linarith
  · intro h
    exact ⟨by linarith, by linarith, by linarith⟩
  · rintro ⟨_, _, h⟩
    linarith
  · intro h
    exact ⟨by linarith, by linarith, by linarith⟩

/-- **(b) The coordinates that occur at count `r`** on a fixed side are exactly those with
`radius v ≤ r`. -/
theorem occurs_iff (side : Bool) (r : ℝ) (v : Space) :
    (∃ x, read side r x ∧ position x = v) ↔ radius v ≤ r := by
  constructor
  · rintro ⟨x, hx, rfl⟩
    rw [← ball side r (position x), recover_read hx]
    exact hx
  · intro h
    exact ⟨recover side r v, (ball side r v).mpr h, decode_position side r v⟩

/-- **(b) The balls are nested** in the count. -/
theorem nested (side : Bool) (r s : ℝ) (v : Space) (h : r ≤ s)
    (a : read side r (recover side r v)) : read side s (recover side s v) :=
  (ball side s v).mpr (le_trans ((ball side r v).mp a) h)

/-- **(b) The observer is the centre.**  The observer's own code has coordinates `0`, of size `0`. -/
theorem position_self (a : Four) : position (a - a) = 0 ∧ radius 0 = 0 := by
  refine ⟨?_, ?_⟩
  · funext i
    simp [position]
  · simp [radius, up, down]

/-- **(a) Uniqueness.**  Two codes read at the same count on the same side with the same
coordinates are equal. -/
theorem unique {side : Bool} {r : ℝ} {x y : Four} (hx : read side r x)
    (hy : read side r y) (he : position x = position y) : x = y := by
  exact (recover_read hx).symm.trans ((congrArg (recover side r) he).trans (recover_read hy))

/-- The coordinate shift from the observer with code `a` to the observer with code `b`. -/
def move (a b : Four) (v : Space) : Space := v + position a - position b

/-- **(c) Another observer.**  The coordinates of every home move by the fixed shift
`position a - position b`. -/
theorem translated (x a b : Four) :
    move a b (position (x - a)) = position (x - b) := by
  funext i
  simp [move, position]
  ring

/-- **(c) Shifts compose.**  Going from `a` to `b` and on to `c` is the same as going from `a` to
`c`. -/
theorem consistent (a b c : Four) (v : Space) :
    move b c (move a b v) = move a c v := by
  unfold move
  rw [sub_add_cancel]

end OPH.InsideOut

assert_no_sorry OPH.InsideOut.recover_read
assert_no_sorry OPH.InsideOut.ball
assert_no_sorry OPH.InsideOut.occurs_iff
assert_no_sorry OPH.InsideOut.nested
assert_no_sorry OPH.InsideOut.position_self
assert_no_sorry OPH.InsideOut.unique
assert_no_sorry OPH.InsideOut.translated
assert_no_sorry OPH.InsideOut.consistent

#print axioms OPH.InsideOut.recover_read
#print axioms OPH.InsideOut.occurs_iff
#print axioms OPH.InsideOut.translated
#print axioms OPH.InsideOut.consistent
