import Mathlib.Algebra.Module.LinearMap.Defs
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Real.Basic

namespace OPH.MamenasVisser.CollectiveTransverseReceiver

/-- A fixed clock with the same measured relative phase on each occupied
lane gives that phase to every coherent preparation of the three lanes. -/
theorem common_clock_superposition {Lane : Type*}
    (clock : Lane → ℂ) (phase : ℂ) (coefficients : Lane → ℂ)
    (same : ∀ i, clock i = phase) :
    (fun i => clock i * coefficients i) = fun i => phase * coefficients i := by
  funext i
  rw [same i]

/-- Two independently calibrated detector directions certify rank two
when their cross-readings vanish and their matching readings are one. -/
theorem independent_detector_directions {V : Type*} [AddCommGroup V] [Module ℝ V]
    (first second : V) (readFirst readSecond : V →ₗ[ℝ] ℝ)
    (firstMatches : readFirst first = 1) (firstCross : readFirst second = 0)
    (secondMatches : readSecond second = 1) (secondCross : readSecond first = 0)
    (a b : ℝ) (relation : a • first + b • second = 0) :
    a = 0 ∧ b = 0 := by
  constructor
  · simpa [firstMatches, firstCross] using congrArg readFirst relation
  · simpa [secondMatches, secondCross] using congrArg readSecond relation

end OPH.MamenasVisser.CollectiveTransverseReceiver
