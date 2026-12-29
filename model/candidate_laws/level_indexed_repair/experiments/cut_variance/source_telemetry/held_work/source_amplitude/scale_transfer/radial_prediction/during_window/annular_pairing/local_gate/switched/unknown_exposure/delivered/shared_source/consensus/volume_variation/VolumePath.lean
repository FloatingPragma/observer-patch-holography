import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.Linarith

namespace OPH.SourceVolume

open scoped Topology

/-- A common differentiable capacity curve allows a calibrated first-order
    volume contrast on a physical two-sided path, including nonzero contrast. -/
theorem capacity_correction (V S A C : ℝ → ℝ) (η dv ds da gain : ℝ)
    (bound : ∀ᶠ t in 𝓝 (0 : ℝ), S t + η * A t ≤ C (V t))
    (full : S 0 + η * A 0 = C (V 0))
    (volume : HasDerivAt V dv 0) (capacity : HasDerivAt C gain (V 0))
    (entropy : HasDerivAt S ds 0) (area : HasDerivAt A da 0) :
    ds + η * da = gain * dv := by
  have top : IsLocalMax (fun t ↦ (S t + η * A t) - C (V t)) 0 :=
    bound.mono fun t h ↦ by dsimp; linarith only [h, full]
  have zero := top.hasDerivAt_eq_zero
    ((entropy.add (area.const_mul η)).sub (capacity.comp 0 volume))
  linarith only [zero]

/-- If the observed volume is stationary to first order and the shared
    capacity curve is regular at the measured volume, exact constancy of
    the entire volume path is unnecessary. -/
theorem first_order_fixed_volume (V S A C : ℝ → ℝ) (η ds da gain : ℝ)
    (bound : ∀ᶠ t in 𝓝 (0 : ℝ), S t + η * A t ≤ C (V t))
    (full : S 0 + η * A 0 = C (V 0))
    (volume : HasDerivAt V 0 0) (capacity : HasDerivAt C gain (V 0))
    (entropy : HasDerivAt S ds 0) (area : HasDerivAt A da 0) :
    ds + η * da = 0 := by
  simpa using capacity_correction V S A C η 0 ds da gain
    bound full volume capacity entropy area

end OPH.SourceVolume
