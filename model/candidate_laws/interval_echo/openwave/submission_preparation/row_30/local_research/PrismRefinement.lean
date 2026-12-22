import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

namespace OPH.LocalPrismRefinement

/-- Before division by the independently measured period squared, subtract
the linear detuning coefficient from the exact material-speed numerator. -/
theorem linear_detuning_split (a d : ℝ) (nonzero : Real.sin d ≠ 0) :
    Real.sin a * Real.sin (a-d) * d / Real.sin d -
        (Real.sin a ^ 2 - Real.sin a * Real.cos a * d) =
      Real.sin a ^ 2 * (d * Real.cos d / Real.sin d - 1) := by
  rw [Real.sin_sub]
  field_simp
  ring

/-- The calibrated detuning and independently enclosed lattice residual both
decrease the squared-frequency record, and their uncertainties add. -/
theorem signed_second_order_enclosure (omega squaredReference detuning lattice
    detuningLow detuningHigh latticeLow latticeHigh : ℝ)
    (split : omega ^ 2 - squaredReference = detuning + lattice)
    (detuningBound : -detuningHigh ≤ detuning ∧ detuning ≤ -detuningLow)
    (latticeBound : -latticeHigh ≤ lattice ∧ lattice ≤ -latticeLow) :
    -(detuningHigh + latticeHigh) ≤ omega ^ 2 - squaredReference ∧
      omega ^ 2 - squaredReference ≤ -(detuningLow + latticeLow) := by
  constructor
  · linarith [detuningBound.1, latticeBound.1]
  · linarith [detuningBound.2, latticeBound.2]

/-- Two independently timed rest-gap records whose outward intervals separate
exclude one common gap on those calibrations. -/
theorem separated_gap_reads (a b ea eb m : ℝ) (separated : a + ea < b - eb)
    (first : |m-a| ≤ ea) (second : |m-b| ≤ eb) : False := by
  have hi := (abs_le.mp first).2
  have lo := (abs_le.mp second).1
  linarith

end OPH.LocalPrismRefinement
