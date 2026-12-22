import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

namespace OPH.MamenasVisser.TripletPhase

abbrev TripletTurn := Matrix (Fin 3) (Fin 3) ℂ

/-- Each retained factor has trivial volume phase, so does the complete word. -/
theorem posted_word_phase (word : List TripletTurn)
    (h : ∀ turn ∈ word, turn.det = 1) : word.prod.det = 1 := by
  induction word with
  | nil => simp
  | cons turn rest ih =>
    have head := h turn List.mem_cons_self
    have tail := ih (fun factor hk => h factor (List.mem_cons_of_mem turn hk))
    simp [Matrix.det_mul, head, tail]

/-- On the alternating three-copy comparison, a central phase is cubed. -/
theorem referenced_phase (turn : TripletTurn) (h : turn.det = 1) (z : ℂ) :
    (z • turn).det = z^3 := by
  simp [h]

/-- A sharp sector's central phase cancels from any unreferenced outcome. -/
theorem unreferenced_phase (phase read : ℂ) (h : phase.normSq = 1) :
    (phase * read).normSq = read.normSq := by
  rw [Complex.normSq_mul, h, one_mul]

end OPH.MamenasVisser.TripletPhase
