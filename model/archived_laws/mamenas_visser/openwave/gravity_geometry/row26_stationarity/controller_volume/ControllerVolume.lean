import Mathlib.Tactic

namespace OPH.MamenasVisser.ControllerVolume

noncomputable def nativePlus (rho : ℝ) : ℝ := (7 + rho) / 12

noncomputable def matchedAcceptance (rho a : ℝ) : ℝ :=
  nativePlus rho * (1/2 + a*(5-rho)) +
    (1-nativePlus rho) * (1/2 + a*(-7-rho))

theorem matched_acceptance_invariant (rho a : ℝ) :
    matchedAcceptance rho a = 1/2 := by
  unfold matchedAcceptance nativePlus
  ring

/-- Costs are signed net work for each public sign and admission event. -/
noncomputable def matchedWork (rho a pp pr mp mr : ℝ) : ℝ :=
  nativePlus rho *
      ((1/2 + a*(5-rho))*pp + (1/2 - a*(5-rho))*pr) +
    (1-nativePlus rho) *
      ((1/2 + a*(-7-rho))*mp + (1/2 - a*(-7-rho))*mr)

/-- The matched class occurs on half of all veto-free starts. Since the total
admission is also half, the factor cancels after normalization per emitted word.
The crossing class and veto frequencies are independent of this strain. -/
theorem signed_controller_contrast (rho a pp pr mp mr : ℝ) :
    matchedWork rho a pp pr mp mr - matchedWork rho (-a) pp pr mp mr =
      2*a*((7+rho)*(5-rho)/12)*((pp-pr)-(mp-mr)) := by
  unfold matchedWork nativePlus
  ring

/-- Veto work is per fair start. Half of veto-free starts enter the matched
class. Total acceptance is half of the veto-free starts on the registered
free-volume arms. Both the crossing and veto costs cancel after division. -/
theorem fair_start_to_emitted (gate veto crossing rho a pp pr mp mr : ℝ)
    (hg : gate ≠ 0) :
    let total (b : ℝ) := veto + gate / 2 * (matchedWork rho b pp pr mp mr + crossing)
    (total a - total (-a)) / (gate / 2) =
      2*a*((7+rho)*(5-rho)/12)*((pp-pr)-(mp-mr)) := by
  dsimp
  rw [← signed_controller_contrast]
  field_simp
  ring

/-- A work meter that charges the sign equally in both admission branches has
zero contribution to the held secant. A cost common to both refusals also cancels. -/
theorem equal_refusal_cost_cancels (rho a p m r : ℝ) :
    matchedWork rho a p (p+r) m (m+r) -
      matchedWork rho (-a) p (p+r) m (m+r) = 0 := by
  rw [signed_controller_contrast]
  ring

/-- If the added work exceeds the measured store uncertainty, its sign fixes
the sign of the total numerator throughout that interval. -/
theorem positive_after_store_error (work store b : ℝ)
    (hwork : b < work) (hstore : -b ≤ store) : 0 < work+store := by
  linarith

/-- Independent clocks giving opposite signed volume differences give opposite
signed negative work secants for the same positive measured work difference. -/
theorem volume_sign_controls_secant (work v₁ v₂ : ℝ)
    (hw : 0 < work) (hv₁ : 0 < v₁) (hv₂ : v₂ < 0) :
    -(work/v₁) < 0 ∧ 0 < -(work/v₂) := by
  exact ⟨neg_neg_of_pos (div_pos hw hv₁), neg_pos.mpr (div_neg_of_pos_of_neg hw hv₂)⟩

end OPH.MamenasVisser.ControllerVolume
