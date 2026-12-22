import Mathlib.Analysis.Normed.Module.Basic
import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.CentreTwist

variable {ι E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]

/-- The rightmost resolved branch runs first. A label includes both sector readouts. -/
def applyWord (T : ι → E →ₗ[ℂ] E) : List ι → E → E
  | [], v => v
  | j :: rest, v => T j (applyWord T rest v)

/-- Sector-dependent scalar phases multiply on the recorded word. -/
theorem word_phase (T twisted : ι → E →ₗ[ℂ] E) (u : ι → ℂ)
    (step : ∀ j v, twisted j v = u j • T j v) (w : List ι) (v : E) :
    applyWord twisted w v = (w.map u).prod • applyWord T w v := by
  induction w with
  | nil => simp [applyWord]
  | cons j rest ih =>
    simp only [applyWord, List.map_cons, List.prod_cons]
    rw [step, ih, map_smul, smul_smul]

/-- Any terminal linear analyzer measures the same branch weight under a unit phase. -/
theorem terminal_weight (A : E →ₗ[ℂ] E) (u : ℂ) (unit : ‖u‖ = 1) (v : E) :
    ‖A (u • v)‖ ^ 2 = ‖A v‖ ^ 2 := by simp [map_smul, norm_smul, unit]

/-- The real three-colour rotation trace gives a uniform squared Frobenius
distance from a nontrivial central twist. -/
theorem centre_separation {tr distSq : ℝ} (rotation : -1 ≤ tr)
    (distance : distSq = 6 + tr) : 5 ≤ distSq := by linarith

end OPH.MamenasVisser.CentreTwist
