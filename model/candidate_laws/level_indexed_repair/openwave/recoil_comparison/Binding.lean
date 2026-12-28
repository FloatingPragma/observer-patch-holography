import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Rest energies are expressed in one unit, c=1. The incoming continuum
threshold, stationary target, closure of the exclusive channels, and the
calibration of the two photon energies are experimental premises. -/
namespace OPH.ReciprocalBinding

theorem capture {S d K : ℝ} (recoil : (S-K)^2 = d^2 + K^2) :
    2*S*K = S^2-d^2 := by nlinarith

theorem breakup {S d T : ℝ} (edge : (d+T)^2 - T^2 = S^2) :
    2*d*T = S^2-d^2 := by nlinarith

theorem binding_positive {S d K : ℝ} (hs : 0 < S) (hd : 0 < d) (hk : 0 < K)
    (forward : 2*S*K = S^2-d^2) : d < S := by
  by_contra! h
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (add_nonneg hd.le hs.le), mul_pos hs hk]

theorem recover {S d K T : ℝ} (hs : 0 < S) (hd : 0 < d) (hk : 0 < K)
    (forward : 2*S*K = S^2-d^2) (reverse : 2*d*T = S^2-d^2) :
    K < T ∧ S-d = 2*K*T/(K+T) ∧
    S = 2*K*T^2/(T^2-K^2) ∧ d = 2*K^2*T/(T^2-K^2) := by
  have bound := binding_positive hs hd hk forward
  have ratio : S*K = d*T := by linarith
  have gap : K < T := by
    by_contra! h
    nlinarith [mul_pos (sub_pos.mpr bound) hk, mul_nonneg hd.le (sub_nonneg.mpr h)]
  have ht := hk.trans gap
  have hsum := add_pos hk ht
  have hdiff : 0 < T^2-K^2 := by
    nlinarith [mul_pos (sub_pos.mpr gap) hsum]
  have hbind : (S-d)*(K+T) = 2*K*T := by
    apply mul_left_cancel₀ hs.ne'
    calc
      S*((S-d)*(K+T)) = (S-d)*(S*K+S*T) := by ring
      _ = (S-d)*(d*T+S*T) := by rw [ratio]
      _ = (S^2-d^2)*T := by ring
      _ = S*(2*K*T) := by rw [← forward]; ring
  have hsGap : S*(T-K) = (S-d)*T := by linarith
  have hdGap : d*(T-K) = (S-d)*K := by linarith
  refine ⟨gap, (eq_div_iff hsum.ne').2 hbind, (eq_div_iff hdiff.ne').2 ?_,
    (eq_div_iff hdiff.ne').2 ?_⟩
  · calc
      S*(T^2-K^2) = S*(T-K)*(K+T) := by ring
      _ = ((S-d)*(K+T))*T := by rw [hsGap]; ring
      _ = 2*K*T^2 := by rw [hbind]; ring
  · calc
      d*(T^2-K^2) = d*(T-K)*(K+T) := by ring
      _ = ((S-d)*(K+T))*K := by rw [hdGap]; ring
      _ = 2*K^2*T := by rw [hbind]; ring

theorem held_threshold {S d K T : ℝ} (hd : 0 < d)
    (forward : 2*S*K = S^2-d^2) (reverse : 2*d*T = S^2-d^2) :
    T = S*K / Real.sqrt (S^2-2*S*K) := by
  have shell : S^2-2*S*K = d^2 := by linarith
  rw [shell, Real.sqrt_sq hd.le]
  apply (eq_div_iff hd.ne').2
  linarith

end OPH.ReciprocalBinding
