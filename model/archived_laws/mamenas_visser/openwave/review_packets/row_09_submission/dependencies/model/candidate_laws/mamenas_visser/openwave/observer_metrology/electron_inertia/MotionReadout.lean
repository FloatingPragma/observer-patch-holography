import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.ElectronInertia

/-- For the finite group-velocity readout c = cos(2g), t = tan(2g),
k = cos(2q), s = sin(2q). The measured squared speed v² obeys the
finite inverse identity throughout the registered positive band. -/
theorem finite_current_inverse (c k t s v : ℝ) (hc : c ≠ 0)
    (hs : s^2 + k^2 = 1) (ht : c^2 * (1 + t^2) = 1)
    (hcurrent : v^2 * (1 - c^2 * k^2) = c^2 * s^2) :
    v^2 * t^2 = s^2 * (1 - v^2) := by
  have hden : 1 - c^2 * k^2 = c^2 * (t^2 + s^2) := by
    linear_combination -ht - c^2 * hs
  rw [hden] at hcurrent
  have h : c^2 * (v^2 * (t^2 + s^2)) = c^2 * s^2 := by
    calc
      _ = v^2 * (c^2 * (t^2 + s^2)) := by ring
      _ = _ := hcurrent
  have h' := mul_left_cancel₀ (pow_ne_zero 2 hc) h
  linarith only [show v^2 * t^2 + v^2 * s^2 = s^2 by simpa [mul_add] using h']

/-- Multiplying every occupied amplitude by a common phase changes neither
the measured transport speed nor the frequency carried by its spatial grating. -/
theorem common_offset_cancels (a b delay elapsed : ℝ) :
    ((b+delay) - (a+delay))*elapsed = (b-a)*elapsed := by ring

/-- Two observed sign correlations eliminate the unknown precession period
of a randomized rail. Here a is the squared speed, u=1-Aₙ and w=1-A₂ₙ. -/
theorem two_lag_velocity_square (a c u w : ℝ) (h1 : u = (1-a)*(1-c))
    (h2 : w = (1-a)*(1-(2*c^2-1))) (hden : 4*u-w ≠ 0) :
    a = 1 - 2*u^2/(4*u-w) := by
  have h : (1-a)*(4*u-w) = 2*u^2 := by
    rw [h1, h2]
    ring
  have h' := (eq_div_iff hden).2 h
  linarith

end OPH.MamenasVisser.ElectronInertia
