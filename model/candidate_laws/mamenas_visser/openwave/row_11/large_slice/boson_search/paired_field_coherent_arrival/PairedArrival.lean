import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Ring

set_option autoImplicit false

namespace OPH.MamenasVisser.PairedArrival

/-- The midpoint magnetic square and the corrected electric square are the
two parts of the staggered energy norm. -/
theorem staggered_energy_factor (electric magnetic curlElectric step : ℝ) :
    (electric ^ 2 + magnetic * (magnetic - step * curlElectric)) / 2 =
      ((magnetic - step * curlElectric / 2) ^ 2 +
        (electric ^ 2 - step ^ 2 * curlElectric ^ 2 / 4)) / 2 := by
  ring

/-- The work-conserving one-excitation read counts a receiver event with
the fraction of the launch energy deposited in the receiver. -/
theorem arrival_fraction (amplitude : ℝ) :
    (amplitude ^ 2 / 2) / (1 / 2) = amplitude ^ 2 := by
  ring

/-- Matched postings on the two rails give the same accepted amplitude.
The Bell coincidence contains the entire paid receiver probability. -/
theorem paired_bell_read (ground excited transfer : ℂ) :
    let a := ground * excited * ground ^ 2 * transfer
    let b := excited * ground * ground ^ 2 * transfer
    Complex.normSq ((a + b) / 2) = (Complex.normSq a + Complex.normSq b) / 2 := by
  dsimp only
  have equal : ground * excited * ground ^ 2 * transfer =
      excited * ground * ground ^ 2 * transfer := by ring
  rw [equal]
  rw [show (excited * ground * ground ^ 2 * transfer +
      excited * ground * ground ^ 2 * transfer) / 2 =
      excited * ground * ground ^ 2 * transfer by ring]
  ring

/-- The bright-minus-dark signed reference isolates the real pickup
amplitude with a positive independent bypass. -/
theorem signed_reference (amplitude bypass commonWeight : ℝ) :
    commonWeight * (amplitude + bypass) ^ 2 / 4 -
      commonWeight * (amplitude - bypass) ^ 2 / 4 =
      commonWeight * amplitude * bypass := by
  ring

end OPH.MamenasVisser.PairedArrival
