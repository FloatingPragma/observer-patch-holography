import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.ColdDaughter

/-- A commuting detector vertex has no amplitude between unequal energy readings.
    This is the matrix-element equation for the two diagonal energy records. -/
theorem off_shell_zero (ein eout : ℝ) (amp : ℂ)
    (hcomm : (eout : ℂ) * amp = amp * (ein : ℂ))
    (hd : eout ≠ ein) : amp = 0 := by
  have h : ((eout : ℂ) - (ein : ℂ)) * amp = 0 := by
    rw [sub_mul, hcomm, mul_comm]
    exact sub_self _
  apply (mul_eq_zero.mp h).resolve_left
  intro he
  apply hd
  exact_mod_cast (sub_eq_zero.mp he)

theorem cold_heavier_daughter (ei ef heat : ℝ) (amp : ℂ) (hup : ei < ef)
    (hq : 0 ≤ heat) (hcomm : ((ef + heat : ℝ) : ℂ) * amp = amp * (ei : ℂ)) :
    amp = 0 := by
  apply off_shell_zero ei (ef + heat) amp hcomm
  linarith

/-- The excess of the final bare energy is measurable as a loss of a calibrated
    battery if that battery is the only other energy carrier. -/
theorem metered_loss (ei ef neutralIn neutralOut batteryIn batteryOut : ℝ)
    (h : ei + neutralIn + batteryIn = ef + neutralOut + batteryOut) :
    batteryIn - batteryOut = (ef - ei) + (neutralOut - neutralIn) := by
  linarith

/-- Absorption can fund a heavier daughter at unchanged battery level. -/
theorem incoming_pair (ei ef neutralIn neutralOut : ℝ)
    (h : ei + neutralIn = ef + neutralOut) :
    ef - ei = neutralIn - neutralOut := by
  linarith

end OPH.MamenasVisser.ColdDaughter

