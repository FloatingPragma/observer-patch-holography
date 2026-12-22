import Mathlib.Algebra.BigOperators.Group.List.Basic
import Mathlib.Algebra.Group.Hom.Basic

namespace OPH.MamenasVisser.BookedFieldControl

variable {Field Read : Type*} [AddCommGroup Field] [AddCommGroup Read]

theorem sum_of_closed_responses (read : Field →+ Read) (responses : List Field)
    (quiet : ∀ r ∈ responses, read r = 0) : read responses.sum = 0 := by
  induction responses with
  | nil => simp
  | cons first tail ih =>
    rw [List.sum_cons, map_add, quiet first (by simp), zero_add]
    exact ih (fun r hr => quiet r (by simp [hr]))

/-- A shared linear field reader that is silent on the allowed controls
    preserves its original distinction after any finite combination of them. -/
theorem unresolved_reader (read : Field →+ Read) (direct returned : Field)
    (separated : read direct ≠ read returned) (responses : List Field)
    (quiet : ∀ r ∈ responses, read r = 0) : direct ≠ returned + responses.sum := by
  intro h
  apply separated
  have viewed := congrArg read h
  simpa [map_add, sum_of_closed_responses read responses quiet] using viewed

end OPH.MamenasVisser.BookedFieldControl
