import Mathlib.Data.List.Basic

namespace OPH.MamenasVisser.ClearHistory

/-- Each element of the word contains a recorded choice, sign and delivered address. -/
def advance {S B : Type*} (step : S → B → S) : S → List B → S
  | s, [] => s
  | s, b :: tail => advance step (step s b) tail

/-- If the conditional clear update does not depend on the pure marked hand,
all clear readouts on any fixed finite public word have that same property. -/
theorem clear_projection {S C B : Type*} (step : S → B → S)
    (clearStep : C → B → C) (clear : S → C)
    (step_projects : ∀ x b, clear (step x b) = clearStep (clear x) b)
    (s : S) (word : List B) :
    clear (advance step s word) = advance clearStep (clear s) word := by
  induction word generalizing s with
  | nil => rfl
  | cons b tail ih =>
    simp only [advance]
    rw [ih, step_projects]

end OPH.MamenasVisser.ClearHistory
