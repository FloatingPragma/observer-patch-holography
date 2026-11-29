import Mathlib.Tactic

namespace OPH.MamenasVisser.ChargeExchange

/-- An incident 01 with two independent equal flip probabilities.
Landing in 00 or 11 changes the two-meter total. -/
theorem unbalanced_outputs (p : ℝ) :
    (1-p)*p + p*(1-p) = 2*p*(1-p) := by ring

theorem four_outcomes_complete (p : ℝ) :
    (1-p)^2 + p^2 + (1-p)*p + p*(1-p) = 1 := by ring

theorem leak_at_partial_turn (p : ℝ) (hp : 0 < p) (hq : p < 1) :
    0 < (1-p)*p + p*(1-p) := by
  rw [unbalanced_outputs]
  exact mul_pos (mul_pos (by norm_num) hp) (sub_pos.mpr hq)

/-- A single booking history with both flips possible suffices for a
positive unconditional total-change probability if other histories
contribute nonnegative probability. -/
theorem live_leak (weight p other : ℝ) (hw : 0 < weight) (hp : 0 < p)
    (hq : p < 1) (ho : 0 ≤ other) :
    0 < weight*((1-p)*p + p*(1-p)) + other :=
  add_pos_of_pos_of_nonneg (mul_pos hw (leak_at_partial_turn p hp hq)) ho

/-- Each independent orthogonal-stock SWAP either holds the reference
phase or multiplies it by u, each with probability one half. -/
noncomputable def liveFringe (u : ℂ) : ℕ → ℂ
  | 0 => 1
  | n+1 => (liveFringe u n + u*liveFringe u n)/2

theorem live_fringe_power (u : ℂ) (n : ℕ) :
    liveFringe u n = ((1+u)/2)^n := by
  induction n with
  | zero => simp [liveFringe]
  | succ n ih => rw [liveFringe, ih, pow_succ]; ring

/-- A coherent or stochastic exchange supported on 01 and 10 preserves
the binary charge sum, irrespective of the swap probability. -/
theorem exchange_sum (p : ℝ) (a b : ℝ) :
    (1-p)*(a+b) + p*(b+a) = a+b := by ring

/-- Every timeout is retained. An error bound ε conditional on reaching
the registered stopping count loses at most the timeout probability q. -/
theorem all_starts_at_stop (q s f ε : ℝ) (hq : 0 ≤ q) (h1 : q ≤ 1)
    (hs : 1 - ε ≤ s) (hf : 0 ≤ f) (he : 0 ≤ ε) :
    1 - ε - q ≤ (1-q)*s + q*f := by
  nlinarith [mul_nonneg hq hf, mul_nonneg hq he,
    mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr hs)]

end OPH.MamenasVisser.ChargeExchange
