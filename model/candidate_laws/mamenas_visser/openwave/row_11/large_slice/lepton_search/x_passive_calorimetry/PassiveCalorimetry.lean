import Mathlib.Tactic

namespace OPH.MamenasVisser.PassiveCalorimetry

/-- With a cold receiver the retained seam amplitudes have support on the
two orderings of the input pair. A terminal joint read preserves its total rung. -/
theorem supported_rung_balance (input donor receiver : ℕ)
    (onPair : (donor = input ∧ receiver = 0) ∨ (donor = 0 ∧ receiver = input)) :
    donor + receiver = input := by
  rcases onPair with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> simp

/-- Equal total rungs imply equal energy only for matched clocks, unless
the terminal receiver records zero gain. -/
theorem two_clock_energy (donorGap receiverGap : ℝ) (input donor receiver : ℕ)
    (balance : donor + receiver = input) :
    donorGap * (donor : ℝ) + receiverGap * (receiver : ℝ) - donorGap * (input : ℝ) =
      (receiverGap - donorGap) * (receiver : ℝ) := by
  have total : (donor : ℝ) + (receiver : ℝ) = (input : ℝ) := by exact_mod_cast balance
  rw [← total]
  ring

/-- A normalized real orbital has equal weights on its two conjugate lines.
The retained comparison to a cold mark recovers half a rung. -/
theorem cold_gain_on_real_orbital (low middle high gain : ℝ)
    (normalized : low + middle + high = 1) (mirror : low = high)
    (gainRead : gain = (middle + 2 * high) / 2) :
    gain = 1 / 2 := by
  linarith

end OPH.MamenasVisser.PassiveCalorimetry
