import Mathlib

namespace OPH.MamenasVisser.HeraldedRelay

/-- Each fresh twofold comparison fixes the trace response and contracts the
    traceless symmetric response by three fifths. -/
theorem repeat_filter {E : Type*} [AddCommGroup E] [Module ℝ E]
    (T : E →ₗ[ℝ] E) (trace five : E) (ht : T trace = trace)
    (hf : T five = (3/5 : ℝ) • five) (n : ℕ) :
    (T : E → E)^[n] (trace + five) = trace + (3/5 : ℝ)^n • five := by
  induction n with
  | zero => simp
  | succ n ih =>
      rw [Function.iterate_succ_apply', ih, map_add, map_smul, ht, hf, smul_smul, pow_succ]

/-- Contraction of the trace pair with the local trace projection gives the
    remote input matrix element divided by nine. -/
theorem remote_entry (input : Fin 3 → Fin 3 → ℂ) (c d : Fin 3) :
    (∑ i : Fin 3, ∑ j : Fin 3,
      (if i = c then (if j = d then input i j else 0) else 0)) / 9 = input c d / 9 := by
  classical
  simp

/-- The all-start error bound rules out a separable successful branch,
    allowing the individual source inputs different success rates. -/
theorem classical_error_floor (p ez ex f : ℝ) (hp : 0 ≤ p)
    (hf : f ≤ 1/3) (h : p-ez-ex ≤ p*f) : 2*p/3 ≤ ez+ex := by
  have hmul := mul_le_mul_of_nonneg_left hf hp
  nlinarith

theorem selected_fidelity_floor (p ez ex f : ℝ) (hp : 0 < p)
    (h : p-ez-ex ≤ p*f) : 1-(ez+ex)/p ≤ f := by
  have hd : 1 - f ≤ (ez+ex)/p := (le_div_iff₀ hp).mpr (by nlinarith)
  linarith

end OPH.MamenasVisser.HeraldedRelay

