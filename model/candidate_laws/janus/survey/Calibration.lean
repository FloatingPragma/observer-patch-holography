import ObserverPatchHolography.EinsteinBranch.StationarityReadout
import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-!
# Two tests of a proposed area calibration

The inputs are local derivatives in nats and in independently measured area
units. The Fisher calculation and physical interpretation are separate.
-/

open Filter
open scoped Topology
open OPH.EinsteinBranch.StationarityReadout

namespace Janus.Survey

/-- A two-sided path realizing the claimed derivatives at a saturated ceiling. -/
def AtCeiling (η ds da : ℝ) : Prop :=
  ∃ volume entropy area ceiling : ℝ → ℝ,
    (∀ᶠ t in 𝓝 (0 : ℝ), volume t = volume 0) ∧
    (∀ᶠ t in 𝓝 (0 : ℝ), entropy t + η * area t ≤ ceiling (volume t)) ∧
    entropy 0 + η * area 0 = ceiling (volume 0) ∧
    HasDerivAt entropy ds 0 ∧ HasDerivAt area da 0

theorem balance {η ds da : ℝ} (h : AtCeiling η ds da) : ds + η * da = 0 := by
  obtain ⟨v, s, a, c, hv, hb, he, hs, ha⟩ := h
  exact saturated_ceiling_on_fixed_volume_path v s a c η ds da hv hb he hs ha

/-- At the (3,1,1,2)/7 preparation the larger entropy derivative must
correspond to the larger contraction. The area unit cancels. -/
theorem two_transfers {η a₂ a₃ : ℝ} (hη : 0 < η)
    (h₂ : AtCeiling η (Real.log 2) (-a₂))
    (h₃ : AtCeiling η (Real.log 3) (-a₃)) : a₂ < a₃ := by
  have hlog : Real.log 2 < Real.log 3 := Real.log_lt_log (by norm_num) (by norm_num)
  by_contra! h
  have hmul := mul_le_mul_of_nonneg_left h hη.le
  linarith only [balance h₂, balance h₃, hlog, hmul]

/-- If the area derivative scales by sixteen, so must the entropy derivative.
Each radius has its own fixed volume, ceiling and path. Only the gain is shared. -/
theorem two_radii {η s t a : ℝ}
    (small : AtCeiling η s a) (large : AtCeiling η t (16 * a)) :
    t = 16 * s := by
  linarith only [balance small, balance large]

/-- Reusing a single book at both radii requires zero entropy slope. -/
theorem whole_book {η s a : ℝ}
    (small : AtCeiling η s a) (large : AtCeiling η s (16 * a)) :
    s = 0 := by
  linarith only [two_radii small large]

#print axioms balance
#print axioms two_transfers
#print axioms two_radii
#print axioms whole_book

end Janus.Survey
