import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.InteriorBlindSpot

/-- A uniform spatial metric comparison and a strict Euclidean detour
bound exclude the interior from a shortest spatial path. -/
theorem longer_detour {chord detour stretch : ℝ}
    (nonneg : 0 ≤ detour) (slack : (stretch * chord)^2 < detour^2) :
    stretch * chord < detour := by
  by_contra! h
  have square : detour^2 ≤ (stretch * chord)^2 :=
    pow_le_pow_left₀ nonneg h 2
  linarith

/-- A smaller lapse can only lengthen optical flight. A minimizing
route outside the changed region gives equality for the measured event pair. -/
theorem same_earliest {Path : Type*} (original changed : Path → ℝ)
    (p : Path) (cost : ∀ q, original q ≤ changed q)
    (best : ∀ q, original p ≤ original q)
    (outside : changed p = original p) :
    ∀ q, changed p ≤ changed q :=
  fun q => outside ▸ (best q).trans (cost q)

/-- The same argument in the opposite order preserves the maximum elapsed
proper time when the lapse shrinks and the best path stays outside. -/
theorem same_maximum {Path : Type*} (original changed : Path → ℝ)
    (p : Path) (cost : ∀ q, changed q ≤ original q)
    (best : ∀ q, original q ≤ original p)
    (outside : changed p = original p) :
    ∀ q, changed q ≤ changed p :=
  fun q => outside ▸ (cost q).trans (best q)

assert_no_sorry longer_detour
assert_no_sorry same_earliest
assert_no_sorry same_maximum
end OPH.ReciprocalSeam.InteriorBlindSpot
