import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic

namespace OPH.SignedReturn

/-- In light-time units a finite inertial middle leg has coordinates
(proper duration, dx/c, dy/c, dz/c). Its Euclidean norm is its duration in
the inertial pilot chart. The sum of the last three coordinates is the
middle's endpoint displacement, without a restriction on intervening turns. -/
theorem pilot_budget {n : ℕ} (leg : Fin n → EuclideanSpace ℝ (Fin 4))
    (dt : Fin n → ℝ) (D outward inward rA rB W s : ℝ)
    (local_duration : ∀ i, ‖leg i‖ = dt i)
    (proper_wait : (∑ i, leg i) 0 = W)
    (displacement : s ^ 2 = ((∑ i, leg i) 1) ^ 2 +
      ((∑ i, leg i) 2) ^ 2 + ((∑ i, leg i) 3) ^ 2)
    (to_receipt : rA ≤ outward) (from_issue : rB ≤ inward)
    (enclosure : outward + (∑ i, dt i) + inward ≤ D) :
    rA + rB + Real.sqrt (W ^ 2 + s ^ 2) ≤ D := by
  have squared := EuclideanSpace.real_norm_sq_eq (∑ i, leg i)
  rw [Fin.sum_univ_four, proper_wait] at squared
  have combined : ‖∑ i, leg i‖ ^ 2 = W ^ 2 + s ^ 2 := by linarith
  have bound : ‖∑ i, leg i‖ ≤ ∑ i, dt i := by
    calc
      ‖∑ i, leg i‖ ≤ ∑ i, ‖leg i‖ := norm_sum_le _ _
      _ = ∑ i, dt i := by simp_rw [local_duration]
  rw [← combined, Real.sqrt_sq (norm_nonneg _)]
  linarith

/-- A pilot travels at speed sqrt(3)/2 in opposite directions for one
chart unit each. Its two-leg proper duration is one; even the middle's
stationary 3/2-unit wait exceeds this. The two causal legs also fit. -/
theorem accelerated_counterexample :
    let v := Real.sqrt 3 / 2
    (0 < v ∧ v < 1) ∧ 2 * Real.sqrt (1 - v ^ 2) = 1 ∧
    (1 / 8 : ℝ) ≤ 1 / 4 ∧ (1 / 8 : ℝ) ≤ 2 - 7 / 4 ∧
    (1 : ℝ) < 7 / 4 - 1 / 4 := by
  dsimp
  have hv := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3)
  have pos := Real.sqrt_nonneg (3 : ℝ)
  have hsq : 1 - (Real.sqrt 3 / 2) ^ 2 = (1 / 2 : ℝ) ^ 2 := by nlinarith
  rw [hsq, Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 1 / 2)]
  exact ⟨⟨by nlinarith, by nlinarith⟩, by norm_num, by norm_num, by norm_num, by norm_num⟩

end OPH.SignedReturn
