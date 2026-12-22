import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Fintype.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith

namespace OPH.MamenasVisser.ColdReferenceLines

/-- If the two registered adjacent gaps are (a) and (b), and (a)
exceeds (2b), the four one-hot lines from their calibrated cold hosts
are distinct. Rescaling by the same positive hand preserves this test. -/
theorem single_cold_line (a b : ℝ) (hb : 0 < b) (hab : 2 * b < a) :
    Function.Injective (![b, 2 * b, a, 2 * a] : Fin 4 → ℝ) := by
  intro i j equalFrequency
  fin_cases i <;> fin_cases j <;> simp at equalFrequency ⊢ <;> linarith

end OPH.MamenasVisser.ColdReferenceLines
