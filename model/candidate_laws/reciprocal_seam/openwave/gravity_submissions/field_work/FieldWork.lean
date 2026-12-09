import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

namespace OPH.ReciprocalSeam.FieldWork

/-- The unit-area field convention, with electric flux in thirds of a charge unit.
    Other sums, including unchanged parts of the mixed term, are collected in rest. -/
noncomputable def energy (rest flux step curl : ℝ) : ℝ :=
  rest + (flux ^ 2 - step * curl * flux) / 18

/-- Two recorded signed flux readings and a booked current measure aperture work. -/
theorem local_flux_work (rest previous current impulse step curl : ℝ)
    (freeStep : step * curl = current - previous) :
    energy rest (current + impulse) step curl - energy rest current step curl =
      (impulse * (previous + current) + impulse ^ 2) / 18 := by
  unfold energy
  rw [freeStep]
  ring

/-- For the calibrated optical tag, the outside flux and exchange outcome
    give the same work, with an oriented tag of one ninth of a charge-third. -/
theorem remote_flux_work (rest tag outside impulse step curl : ℝ)
    (freeStep : step * curl = -outside - tag / 9) :
    energy rest (-outside + impulse) step curl - energy rest (-outside) step curl =
      (impulse * (tag / 9 - outside) + impulse ^ 2) / 18 := by
  rw [local_flux_work rest (tag / 9) (-outside) impulse step curl freeStep]
  ring

end OPH.ReciprocalSeam.FieldWork
