import Mathlib.Tactic

namespace ReciprocalSeam.BridgeDressing

/-- A leaf with a neutral upper is compensated by a determinant,
a leaf with a lower by a vacancy. Fluxes use signed thirds. -/
def tip (upper : Bool) : ℚ := if upper then 0 else -3
def parent (upper : Bool) : ℚ := if upper then -3 else 0
theorem fixed_cell (x : Bool) : tip x + parent x = -3 := by
  cases x <;> norm_num [tip,parent]

theorem equal_energy (x : Bool) : tip x ^ 2 = 3 * (-tip x) := by
  cases x <;> norm_num [tip]

theorem bridge_price (x : Fin 6 → Bool) (charged : (∑ i, tip (x i)) = -9) :
    (∑ i, tip (x i) ^ 2)/36 = 3/4 := by
  simp_rw [equal_energy]
  rw [← Finset.mul_sum, Finset.sum_neg_distrib, charged]
  norm_num

/-- No relative field phase from a bridge if the total bridge work is fixed.
The exterior term is arbitrary and can depend on every live coordinate. -/
theorem same_electric_factor (x y : Fin 6 → Bool)
    (hx : (∑ i, tip (x i)) = -9) (hy : (∑ i, tip (y i)) = -9)
    (phase : ℚ → ℂ) (other : ℚ) :
    phase (other + (∑ i, tip (x i)^2)/36) =
      phase (other + (∑ i, tip (y i)^2)/36) := by
  rw [bridge_price _ hx,bridge_price _ hy]

variable {ι F : Type*} [AddCommGroup F] [Module ℂ F]

/-- If a field step in the dressed frame acts by the same operator V on
every component, any finite number of steps transports each component by
that same power. -/
theorem all_steps (U : (ι → F) → (ι → F)) (V : F →ₗ[ℂ] F)
    (local_step : ∀ v i, U v i = V (v i))
    (n : ℕ) (c : ι → ℂ) (input : F) (i : ι) :
    (U^[n] (fun j => c j • input)) i = c i • (V^[n] input) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply', local_step, ih,
      map_smul]

/-- In particular the same complete comparison can be repeated after release
without resolving the intervening field. -/
theorem paired_comparison [Fintype ι] (U : (ι → F) → (ι → F)) (V : F →ₗ[ℂ] F)
    (local_step : ∀ v i, U v i = V (v i)) (n : ℕ) (c d : ι → ℂ)
    (input : F) (amplitude : ℂ) (reading : ∑ i, d i * c i = amplitude) :
    ∑ i, d i • (U^[n] (fun j => c j • input)) i = amplitude • (V^[n] input) := by
  simp_rw [all_steps U V local_step n c input, smul_smul]
  rw [← Finset.sum_smul, reading]

/-- Summing amplitudes over ten equal mirror approaches gives a matched
amplitude of one tenth, for every input component. -/
theorem bright_match (c : ℂ) : Complex.normSq (c/10) = Complex.normSq c / 100 := by
  simp [map_div₀,Complex.normSq_ofNat]
  ring

end ReciprocalSeam.BridgeDressing
