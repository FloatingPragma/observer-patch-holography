import Mathlib.Data.Complex.Basic
import Mathlib.Logic.Relation

namespace ReciprocalSeam.OrdinaryHistory

abbrev Load := Fin 3

/-- The possible before and after readings of one owner in an ordinary
    comparison. A strict service writes a single at both ends. -/
inductive Read : Load → Load → Prop
  | unchanged (a : Load) : Read a a
  | vacancy : Read 0 1
  | double : Read 2 1

theorem history_same_or_single {a b : Load} (history : Relation.ReflTransGen Read a b) :
    b = a ∨ b = 1 := by
  induction history with
  | refl => exact Or.inl rfl
  | tail previous step ih =>
      cases step with
      | unchanged => exact ih
      | vacancy => exact Or.inr rfl
      | double => exact Or.inr rfl

/-- Once a receiver registers a single, an arbitrary choice of subsequent
    ordinary contacts can never restore the previous extreme. -/
theorem single_persists {b : Load} (history : Relation.ReflTransGen Read 1 b) : b = 1 :=
  (history_same_or_single history).elim id id

theorem no_nontrivial_cycle {a b : Load}
    (there : Relation.ReflTransGen Read a b) (back : Relation.ReflTransGen Read b a) :
    b = a := by
  rcases history_same_or_single there with same | one
  · exact same
  · subst b
    exact (single_persists back).symm

/-- A projection of the observed sharp outcomes produces no nontrivial
    stroboscopic phase in an eigenmode of the pulled-back readout. The
    hypothesis is discharged by a complete ordinary sweep and settlement. -/
theorem repeatable_readout_weight {X : Type*} (step : X → X)
    (fixed : ∀ x, step (step x) = step x) (read : X → ℂ) (weight : ℂ)
    (mode : ∀ x, read (step x) = weight * read x)
    {witness : X} (visible : read witness ≠ 0) :
    weight = 0 ∨ weight = 1 := by
  by_cases zero : weight = 0
  · exact Or.inl zero
  · apply Or.inr
    have eq : weight * read witness = weight * (weight * read witness) := calc
      weight * read witness = read (step witness) := (mode witness).symm
      _ = read (step (step witness)) := congrArg read (fixed witness).symm
      _ = weight * (weight * read witness) := by rw [mode (step witness), mode witness]
    have cancelled := mul_left_cancel₀ zero eq
    apply mul_right_cancel₀ visible
    simpa only [one_mul] using cancelled.symm

end ReciprocalSeam.OrdinaryHistory
