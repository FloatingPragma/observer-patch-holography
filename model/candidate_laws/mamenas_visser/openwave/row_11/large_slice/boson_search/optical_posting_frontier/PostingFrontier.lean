import Mathlib.Data.List.Basic

namespace OPH.MamenasVisser.PostingFrontier

/-- The outside step takes its own material and control, and the complete
word from the contacts with the source. Keep those postings in the history. -/
def recordHistory {Local Word Control Record : Type*}
    (step : Local → Word → Control → Local × Record) :
    Local → List (Word × Control) → List (Word × Record)
  | _, [] => []
  | material, (word, ctrl) :: rest =>
    let (next, record) := step material word ctrl
    (word, record) :: recordHistory step next rest

theorem recorded_words {Local Word Control Record : Type*}
    (step : Local → Word → Control → Local × Record)
    (initial : Local) (tape : List (Word × Control)) :
    (recordHistory step initial tape).map Prod.fst = tape.map Prod.fst := by
  induction tape generalizing initial with
  | nil => rfl
  | cons entry rest ih =>
    obtain ⟨word, ctrl⟩ := entry
    simp [recordHistory, ih]

private theorem tape_eq {Word Control : Type*} {left right : List (Word × Control)}
    (words : left.map Prod.fst = right.map Prod.fst)
    (controls : left.map Prod.snd = right.map Prod.snd) : left = right := by
  induction left generalizing right with
  | nil => cases right <;> simp_all
  | cons a rest ih =>
    cases right with
    | nil => simp at words
    | cons b tail =>
      simp only [List.map_cons, List.cons.injEq] at words controls ⊢
      exact ⟨Prod.ext words.1 controls.1, ih words.2 controls.2⟩

/-- At equal initial local material and controls, the complete shared source
words determine all outside readings. The record includes these words. -/
theorem same_exterior_records_iff {Local Word Control Record : Type*}
    (step : Local → Word → Control → Local × Record) (initial : Local)
    {left right : List (Word × Control)}
    (controls : left.map Prod.snd = right.map Prod.snd) :
    recordHistory step initial left = recordHistory step initial right ↔
      left.map Prod.fst = right.map Prod.fst := by
  constructor
  · intro agreed
    simpa only [recorded_words] using congrArg (List.map Prod.fst) agreed
  · intro words
    rw [tape_eq words controls]

end OPH.MamenasVisser.PostingFrontier
