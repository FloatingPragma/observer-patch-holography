import Init

namespace AdaptiveSurvey

variable {State Setting Reading : Type}

/-- A probe can choose each setting as a function of its entire previous record. -/
def transcript (step : State → Setting → Reading × State)
    (choose : List Reading → Setting) : Nat → State → List Reading → List Reading
  | 0, _, history => history
  | n + 1, state, history =>
    let event := step state (choose history)
    transcript step choose n event.2 (event.1 :: history)

/-- Any finite outside-controlled programme preserves indistinguishability when the
named relation is preserved by each admissible common setting. A private random tape
can be fixed before applying the result. -/
theorem adaptive (step : State → Setting → Reading × State)
    (choose : List Reading → Setting) (R : State → State → Prop)
    (preserves : ∀ s t d, R s t →
      (step s d).1 = (step t d).1 ∧ R (step s d).2 (step t d).2)
    (n : Nat) (s t : State) (history : List Reading) (same : R s t) :
    transcript step choose n s history = transcript step choose n t history := by
  induction n generalizing s t history with
  | zero => rfl
  | succ n ih =>
    obtain ⟨hr, hs⟩ := preserves s t (choose history) same
    simp only [transcript]
    rw [hr]
    exact ih _ _ _ hs

#print axioms adaptive
end AdaptiveSurvey
