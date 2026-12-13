import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Two opposite turns on the same two inputs. Moment assignment and
    momentum advances are hypotheses. No conclusion about native boosts. -/

namespace ReciprocalSeam.Row02.Twins

/-- The coefficients at stay agree even before taking the contrast. -/
theorem changes (J u ℓ F : ℝ) :
    (2/16-10/16)*J + (1/16-1/16)*(J+u) + (13/16-5/16)*(J+ℓ+F) = (ℓ+F)/2 ∧
    (10/16-2/16)*J + (1/16-1/16)*(J+u) + (5/16-13/16)*(J+ℓ+F) = -(ℓ+F)/2 := by
  constructor <;> ring

theorem recover (ℓ F Sa Sb Ka Kb : ℝ)
    (a : Ka = (ℓ+F)/2 + Sa) (b : Kb = -(ℓ+F)/2 + Sb) (same : Sa = Sb) :
    ℓ = Ka - Kb - F := by linarith

theorem reading_error (ℓ F measured Sa Sb Ka Kb ea eb es ef : ℝ)
    (a : |Ka - ((ℓ+F)/2 + Sa)| ≤ ea)
    (b : |Kb - (-(ℓ+F)/2 + Sb)| ≤ eb)
    (support : |Sa - Sb| ≤ es) (field : |measured - F| ≤ ef) :
    |Ka - Kb - measured - ℓ| ≤ ea + eb + es + ef := by
  rw [abs_le] at a b support field ⊢
  constructor <;> linarith

/-- The same fresh support momentum change d in the two directions forces
    equal advances at common duration and common conversion t. -/
theorem isolated (ℓ F Pa Pb d t S : ℝ)
    (forward : Pa = Pb + d) (backward : Pb = Pa + d)
    (a : t * Pa = (ℓ+F)/2 + S) (b : t * Pb = -(ℓ+F)/2 + S) :
    ℓ + F = 0 := by
  have h : Pa = Pb := by linarith
  rw [h] at a
  linarith

end ReciprocalSeam.Row02.Twins
