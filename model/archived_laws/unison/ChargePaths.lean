import Std

/-! Local implications used in charge_paths.py. All readings here are
classical reports. A tag on two equal charges is not a reported quantity. -/
namespace Unison.ChargePaths

def share (a b w : Nat) := (a+b+w)/2

/-- The measured side of the comparison determines the choice at an odd total. -/
theorem firstDifference (a b w z : Nat) (hw : w ≤ 1) (hz : z ≤ 1)
    (diff : share a b w ≠ share a b z) :
    (a+b)%2 = 1 ∧ w ≠ z ∧ share a b w = (a+b)/2+w := by
  unfold share at *
  omega

/-- When a change is compulsory at an odd contact, both ends exchange loads. -/
theorem forcedMove (a b w : Nat) (ha : a ≤ 2) (hb : b ≤ 2) (hw : w ≤ 1)
    (odd : (a+b)%2 = 1) (moves : share a b w ≠ a) :
    share a b w = b ∧ share b a (1-w) = a := by
  unfold share at *
  omega

/-- The path alphabet covers every one-contact step. Only opposite marks
can disappear, in pairs. Equal marks have only the unchanged reading. -/
theorem step (a b w : Nat) (ha : a ≤ 2) (hb : b ≤ 2) (hw : w ≤ 1) :
    let x := share a b w
    let y := share b a (1-w)
    (x ≤ 2 ∧ x ≤ a+1 ∧ a ≤ x+1) ∧ x+y = a+b ∧
      ((x = a ∧ y = b) ∨ (x = b ∧ y = a) ∨
       (a+b = 2 ∧ x = 1 ∧ y = 1)) := by
  unfold share
  omega

/-- A local support test can never delete a globally consistent path. -/
def prune {α : Type} (src dst : α → Prop) (link : α → α → Prop) (y : α) : Prop :=
  dst y ∧ ∃ x, src x ∧ link x y

theorem preserve {α : Type} (src dst : α → Prop) (link : α → α → Prop)
    (x y : α) (hx : src x) (hy : dst y) (ok : link x y) :
    prune src dst link y :=
  ⟨hy, x, hx, ok⟩

/-- A home which never changes at a comparison carries its opening to the close. -/
theorem silence (a b c d : Nat) (quiet : ¬ (a ≠ b ∨ b ≠ c ∨ c ≠ d)) :
    a = b ∧ b = c ∧ c = d := by omega

/-- A list of contacts, each with a pair of reports, applied to a load
map. Each step sees its own contact label and the comparison bit. -/
def trace {Q E : Type} (step : Q → E → Bool → Q) (q : Q) :
    List (E × Int × Int) → List Q
  | [] => [q]
  | (e, x, y) :: rest => q :: trace step (step q e (decide (x > y))) rest

/-- A different common offset at every comparison preserves every load map
on the same list. Integers suffice for reports with a common denominator. -/
theorem commonField {Q E : Type} (step : Q → E → Bool → Q) (q : Q)
    (xs : List (E × Int × Int × Int)) :
    trace step q (xs.map fun (e, x, y, d) => (e, x+d, y+d)) =
    trace step q (xs.map fun (e, x, y, _) => (e, x, y)) := by
  induction xs generalizing q with
  | nil => rfl
  | cons head tail ih =>
    obtain ⟨e, x, y, d⟩ := head
    have order : decide (x+d > y+d) = decide (x > y) := by
      exact decide_eq_decide.mpr (by omega)
    simp only [List.map_cons, trace, order, ih]

end Unison.ChargePaths
