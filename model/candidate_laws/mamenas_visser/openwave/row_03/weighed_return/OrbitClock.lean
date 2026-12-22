import Geometry.InternalClockRestFrequency
import Mathlib.Tactic

namespace OPH.MamenasVisser.WeighedReturn

open OPH.C1Lorentz

/-- The same unobserved source phase is allowed at launch. Only the ratio of
two terminal quadrature records is identified with the standard-frame clock. -/
theorem observed_frame_clock (mass step : ℝ) (frame : FrameHyperboloid) (z : ℕ → ℂ)
    (read : ∀ n, z (n+1) = z n * Complex.exp (-Complex.I * ((mass * step : ℝ) : ℂ)))
    (n : ℕ) : z n = z 0 * internalClock mass frame (n * step) := by
  simp only [internalClock_eq_exp]
  induction n with
  | zero => simp
  | succ n ih =>
    rw [read, ih, mul_assoc, ← Complex.exp_add]
    congr 2
    push_cast
    ring

/-- A nonzero measured recoil is necessary for any finite mass shell with
positive signal speed and a nonzero measured winding. -/
theorem parked_excludes_mass_shell (rest momentum : ℝ) (hk : momentum ≠ 0) :
    ¬ (rest + 0)^2 = rest^2 + momentum^2 := by
  intro shell
  have pos := sq_pos_of_ne_zero hk
  nlinarith

/-- A common scalar phase of the two occupied amplitudes cancels in
their observable cross term. The relative turn advances the returned clock. -/
theorem axial_circular_read (a c h t : ℂ) (unit : h * star h = 1) :
    2 * (h * a) * star (h * t * c) = (2 * a * star c) * star t := by
  calc
    _ = ((2 * a * star c) * star t) * (h * star h) := by simp only [star_mul]; ring
    _ = _ := by rw [unit, mul_one]

end OPH.MamenasVisser.WeighedReturn
