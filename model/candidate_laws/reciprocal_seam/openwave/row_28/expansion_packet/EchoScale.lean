import Mathlib

/-! One-receiver timing/crest readback. Optical reciprocity, prompt
reflection, and the fixed comoving comparison are explicit hypotheses.
No use of a receiver-independent origin or absolute distant clock. -/
namespace OPH.ReciprocalSeam.ExpandingEcho

open Real

theorem echo_average_from_return_frequency
    (s r logScaleS logScaleR q : ℝ)
    (hq : q = exp (logScaleS - logScaleR)) :
    -log q / (r-s) = (logScaleR-logScaleS)/(r-s) := by
  rw [hq, log_exp]
  congr 1
  ring

theorem fixed_rate_from_return_frequency
    (s r h q : ℝ) (ht : s < r)
    (hq : q = exp (-h*(r-s))) :
    -log q / (r-s) = h := by
  rw [hq, log_exp]
  apply (div_eq_iff (ne_of_gt (sub_pos.mpr ht))).mpr
  ring

theorem held_redshift_ratio
    (h K r₁ r₂ z₁ z₂ : ℝ)
    (hk : 0 < K)
    (hz₁ : z₁ = K*exp (h*r₁))
    (hz₂ : z₂ = K*exp (h*r₂)) :
    z₂/z₁ = exp (h*(r₂-r₁)) := by
  have nonzero : z₁ ≠ 0 := by
    rw [hz₁]
    exact ne_of_gt (mul_pos hk (exp_pos _))
  apply (div_eq_iff nonzero).mpr
  rw [hz₁, hz₂]
  calc
    K*exp (h*r₂) = K*exp (h*(r₂-r₁) + h*r₁) := by
      congr 2
      ring
    _ = exp (h*(r₂-r₁))*(K*exp (h*r₁)) := by
      rw [exp_add]
      ring

theorem echo_redshift_on_constant_branch
    (h K s r q : ℝ)
    (flight : exp (-h*s) = exp (-h*r) + K)
    (fq : q = exp (-h*(r-s))) :
    1/q-1 = K*exp (h*r) := by
  rw [fq, show -h*(r-s) = -(h*(r-s)) by ring, exp_neg, one_div, inv_inv]
  have hfactor : exp (-h*s)*exp (h*r) = exp (h*(r-s)) := by
    rw [← exp_add]
    congr 1
    ring
  rw [← hfactor, flight, add_mul, ← exp_add]
  rw [show -h*r+h*r = 0 by ring, exp_zero]
  ring

theorem rate_interval_from_stamps
    (qₗ q qᵤ Tₗ T Tᵤ : ℝ)
    (hql : 0 < qₗ) (cl : qₗ ≤ q) (cu : q ≤ qᵤ) (one : qᵤ ≤ 1)
    (htl : 0 < Tₗ) (tl : Tₗ ≤ T) (tu : T ≤ Tᵤ) :
    -log qᵤ / Tᵤ ≤ -log q / T ∧ -log q / T ≤ -log qₗ / Tₗ := by
  have qpos : 0 < q := lt_of_lt_of_le hql cl
  have qupos : 0 < qᵤ := lt_of_lt_of_le qpos cu
  have Tpos : 0 < T := lt_of_lt_of_le htl tl
  have Tupos : 0 < Tᵤ := lt_of_lt_of_le Tpos tu
  have ulog : 0 ≤ -log qᵤ := neg_nonneg.mpr (log_nonpos (le_of_lt qupos) one)
  have qlog : 0 ≤ -log q := neg_nonneg.mpr (log_nonpos (le_of_lt qpos) (cu.trans one))
  constructor
  · calc
      -log qᵤ / Tᵤ ≤ -log qᵤ / T := div_le_div_of_nonneg_left ulog Tpos tu
      _ ≤ -log q / T := div_le_div_of_nonneg_right
          (neg_le_neg ((strictMonoOn_log.monotoneOn qpos qupos) cu)) (le_of_lt Tpos)
  · calc
      -log q / T ≤ -log q / Tₗ := div_le_div_of_nonneg_left qlog htl tl
      _ ≤ -log qₗ / Tₗ := div_le_div_of_nonneg_right
          (neg_le_neg ((strictMonoOn_log.monotoneOn hql qpos) cl)) (le_of_lt htl)

/- A flat bench of fixed duration T, observed through the clock g for which
exp(-Hg(u)) = a-bu, has exactly the comoving constant-flight invariant. -/
theorem nonaffine_clock_fakes_comoving_echo
    (H a b T launch : ℝ) (g : ℝ → ℝ)
    (startClock : Real.exp (-H * g launch) = a - b * launch)
    (endClock : Real.exp (-H * g (launch + T)) = a - b * (launch + T)) :
    Real.exp (-H * g launch) - Real.exp (-H * g (launch + T)) = b * T := by
  rw [startClock, endClock]
  ring

theorem nonaffine_clock_fakes_the_carrier_ratio
    (H a b T launch : ℝ) (g : ℝ → ℝ)
    (startClock : Real.exp (-H * g launch) = a - b * launch)
    (endClock : Real.exp (-H * g (launch + T)) = a - b * (launch + T)) :
    (a - b * (launch + T)) / (a - b * launch) =
      Real.exp (-H * (g (launch + T) - g launch)) := by
  rw [← startClock, ← endClock, ← Real.exp_sub]
  congr 1
  ring

end OPH.ReciprocalSeam.ExpandingEcho
