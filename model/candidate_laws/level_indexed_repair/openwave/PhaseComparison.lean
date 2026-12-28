import Mathlib.Tactic

/-! # Rest phase from a spatial recoil calibration

Use c = 1 and one signed longitudinal direction. At matched events the
independently identified rest frame has zero momentum and zero spatial phase
gradient. The two transformation laws below attach the measured recoil and
the gradient of the same scalar phase to the same boost. The spatial
calibration is a separate reading. These statements take the existence of a
free phase-bearing mode and the clock, ruler and boost calibrations as premises.
-/

namespace OPH.PhaseComparison

/-- Spatial readings of one mode with rest energy E and rest angular frequency ω.
The two equations are the spatial components of the independent boost laws
at zero rest momentum and zero rest wave number. -/
structure RestBoost (E ω : ℝ) where
  gamma : ℝ
  speed : ℝ
  momentum : ℝ
  waveNumber : ℝ
  momentum_eq : momentum = -(gamma * speed) * E
  waveNumber_eq : waveNumber = -(gamma * speed) * ω

/-- A mismatch on the moving spatial instrument scales the mismatch of the
rest energy and temporal phase reading by the known boost coefficient. -/
theorem spatial_residual {E ω : ℝ} (r : RestBoost E ω) (hbar : ℝ) :
    hbar * r.waveNumber - r.momentum = -(r.gamma * r.speed) * (hbar * ω - E) := by
  rw [r.waveNumber_eq, r.momentum_eq]
  ring

/-- A nonzero boost and an independently calibrated spatial recoil fix the
temporal scale without assuming a value for the rest frequency. -/
theorem rest_energy {E ω hbar : ℝ} (r : RestBoost E ω)
    (hγ : r.gamma ≠ 0) (hv : r.speed ≠ 0)
    (recoil : hbar * r.waveNumber = r.momentum) : hbar * ω = E := by
  have product : -(r.gamma * r.speed) * (hbar * ω - E) = 0 := by
    rw [← spatial_residual r hbar, recoil, sub_self]
  exact sub_eq_zero.mp ((mul_eq_zero.mp product).resolve_left (neg_ne_zero.mpr (mul_ne_zero hγ hv)))

/-- With exact boost attachments, a spatial calibration tolerance ε gives
a rest-energy error bounded by ε divided by the measured boost magnitude. -/
theorem rest_error {E ω hbar ε : ℝ} (r : RestBoost E ω)
    (hγ : r.gamma ≠ 0) (hv : r.speed ≠ 0)
    (recoil : |hbar * r.waveNumber - r.momentum| ≤ ε) :
    |hbar * ω - E| ≤ ε / |r.gamma * r.speed| := by
  rw [spatial_residual, abs_mul, abs_neg] at recoil
  exact (le_div_iff₀ (abs_pos.mpr (mul_ne_zero hγ hv))).2 (by simpa [mul_comm] using recoil)

/-- Two rest epochs of the same energy with the same spatial action unit
can use different nonzero boosts to compare their rates. -/
theorem two_epochs {E ω₁ ω₂ hbar : ℝ} (a : RestBoost E ω₁) (b : RestBoost E ω₂)
    (hh : hbar ≠ 0) (haγ : a.gamma ≠ 0) (hav : a.speed ≠ 0)
    (hbγ : b.gamma ≠ 0) (hbv : b.speed ≠ 0)
    (ra : hbar * a.waveNumber = a.momentum) (rb : hbar * b.waveNumber = b.momentum) :
    ω₁ = ω₂ := by
  exact mul_left_cancel₀ hh ((rest_energy a haγ hav ra).trans (rest_energy b hbγ hbv rb).symm)

/-- A second Lorentz boost of the measured rest phase gives the held
frequency–wave-number relation. Its normalization is independently checked. -/
theorem held_dispersion {ω γ v ωb kb : ℝ} (boost : γ ^ 2 * (1 - v ^ 2) = 1)
    (timePhase : ωb = γ * ω) (spacePhase : kb = -(γ * v) * ω) :
    ωb ^ 2 - kb ^ 2 = ω ^ 2 := by
  rw [timePhase, spacePhase]
  calc
    (γ * ω) ^ 2 - (-(γ * v) * ω) ^ 2 = (γ ^ 2 * (1 - v ^ 2)) * ω ^ 2 := by ring
    _ = ω ^ 2 := by rw [boost, one_mul]

/-- The first boost fixes the mass term from recoil. The second is held
out of that calibration and uses only its own Lorentz phase readings. -/
theorem held_energy_dispersion {E ω hbar γ v ωb kb : ℝ} (r : RestBoost E ω)
    (hγ : r.gamma ≠ 0) (hv : r.speed ≠ 0) (recoil : hbar * r.waveNumber = r.momentum)
    (boost : γ ^ 2 * (1 - v ^ 2) = 1)
    (timePhase : ωb = γ * ω) (spacePhase : kb = -(γ * v) * ω) :
    hbar ^ 2 * (ωb ^ 2 - kb ^ 2) = E ^ 2 := by
  rw [held_dispersion boost timePhase spacePhase, ← mul_pow, rest_energy r hγ hv recoil]

/-- At zero relative speed the spatial equality holds for every rest rate,
including rates unrelated to the chosen rest energy. -/
theorem zero_speed_blind (E ω hbar : ℝ) :
    ∃ r : RestBoost E ω, r.gamma = 1 ∧ r.speed = 0 ∧ hbar * r.waveNumber = r.momentum := by
  refine ⟨⟨1, 0, 0, 0, by simp, by simp⟩, rfl, rfl, ?_⟩
  simp

#print axioms rest_energy
#print axioms rest_error
#print axioms two_epochs
#print axioms held_dispersion
#print axioms held_energy_dispersion
#print axioms zero_speed_blind

end OPH.PhaseComparison
