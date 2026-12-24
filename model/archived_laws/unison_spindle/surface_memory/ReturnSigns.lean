import Std

/-! Conditional on the fixed settings and detector errors, the no-response
hypothesis lets each decision depend on all earlier choices. The selection
and the number of graded groups must remain invariant. Fairness of the
underlying choices is a separate premise of the experiment. -/

namespace Spindle.Returns

/-- History is stored most recent bit first. -/
abbrev Decision := List Bool → Bool

def scores (guess : Decision) (past : List Bool) : List Bool → List Bool
  | [] => []
  | b :: rest => (b == guess past) :: scores guess (b :: past) rest

def recover (guess : Decision) (past : List Bool) : List Bool → List Bool
  | [] => []
  | ok :: rest =>
    let b := if ok then guess past else !(guess past)
    b :: recover guess (b :: past) rest

variable (guess : Decision)

theorem score_length (past word : List Bool) :
    (scores guess past word).length = word.length := by
  induction word generalizing past with
  | nil => rfl
  | cons b rest ih => simp [scores, ih]

theorem recover_scores (past word : List Bool) :
    recover guess past (scores guess past word) = word := by
  induction word generalizing past with
  | nil => rfl
  | cons b rest ih =>
    cases b <;> cases h : guess past <;> simp [scores, recover, h, ih]

theorem scores_recover (past word : List Bool) :
    scores guess past (recover guess past word) = word := by
  induction word generalizing past with
  | nil => rfl
  | cons ok rest ih =>
    cases ok <;> cases h : guess past <;> simp [scores, recover, h, ih]

/-- Every finite pattern of hits has exactly one source word of the same length.
In particular, under equal weights on the source words all hit patterns have
equal weights, even when a later prediction uses earlier signs. -/
theorem one_word (past hits : List Bool) :
    ∃ word, word.length = hits.length ∧ scores guess past word = hits ∧
      ∀ other, scores guess past other = hits → other = word := by
  refine ⟨recover guess past hits, ?_, scores_recover guess past hits, ?_⟩
  · have h := score_length guess past (recover guess past hits)
    rw [scores_recover] at h
    exact h.symm
  · intro other h
    rw [← h, recover_scores]

end Spindle.Returns
