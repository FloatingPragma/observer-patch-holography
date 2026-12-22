import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.PostedResponse

open scoped BigOperators

/-- A shared word selects a receiver-local read. An independently prepared
receiver with the same word law produces the same mean. -/
def meanFromWord {Word : Type*} [Fintype Word]
    (law : ℝ → Word → ℝ) (read : Word → ℝ) (p : ℝ) : ℝ :=
  ∑ word, law p word * read word

theorem matched_overlap_reads {Word : Type*} [Fintype Word]
    (law : ℝ → Word → ℝ) (read : Word → ℝ) {p q : ℝ} (matched : p = q) :
    meanFromWord law read p = meanFromWord law read q := by
  rw [matched]

/-- At a single appointment an analyzer that receives only the word responds
through one common scalar, even when all possible words are kept. -/
theorem response_slope {overlap read : ℝ → ℝ} {t localSlope overlapSlope : ℝ}
    (localRead : HasDerivAt read localSlope (overlap t))
    (source : HasDerivAt overlap overlapSlope t) :
    HasDerivAt (fun s ↦ read (overlap s)) (localSlope * overlapSlope) t :=
  localRead.comp t source

/-- Any two receiver reads and two source directions have a zero response
minor on the same calibrated receiver and scalar posting law. -/
theorem response_minor_zero (read₁ read₂ direction₁ direction₂ : ℝ) :
    (read₁ * direction₁) * (read₂ * direction₂) -
      (read₁ * direction₂) * (read₂ * direction₁) = 0 := by
  ring

end OPH.MamenasVisser.PostedResponse
