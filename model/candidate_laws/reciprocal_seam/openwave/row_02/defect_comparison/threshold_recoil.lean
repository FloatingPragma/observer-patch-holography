import ObserverPatchHolography.EinsteinBranch.RecordMass

/-! Finite consequences of neutral-work and paired-recoil records.
All quantities use a single energy unit, and p² terms include c².
The physical threshold, freely recoiling carriers and measured kinetic
energies are independent inputs to the readout. -/

namespace ReciprocalSeam.ThresholdRecoil

/-- A charge-weighted offset cancels on any transition with the same
total charge at both ends, including a compensating source or reference. -/
theorem work_with_balanced_charge (e₁ e₂ q₁ q₂ coeff : ℝ) (hq : q₁ = q₂) :
    (e₁ + coeff * q₁) - (e₂ + coeff * q₂) = e₁ - e₂ := by
  rw [hq]
  ring

/-- If the two rest energies sum to the calibrated threshold T, the
mass shells convert the stopping-work split into the negative leg's
rest energy. The residual r is (c p₋)² − (c p₊)². -/
theorem paired_recoil_with_residual (em ep T a b pm2 pp2 r : ℝ)
    (ht : T = em + ep) (hm : (em+a)^2 = em^2 + pm2)
    (hp : (ep+b)^2 = ep^2 + pp2) (hr : r = pm2 - pp2)
    (hk : a+b ≠ 0) :
    em = (2*T*b + b^2 - a^2 + r)/(2*(a+b)) := by
  apply (eq_div_iff (mul_ne_zero (by norm_num) hk)).2
  rw [ht, hr]
  nlinarith [hm, hp]

/-- The unknown recoil scale cancels for two equal-magnitude momenta. -/
theorem paired_recoil (em ep T a b p2 : ℝ) (ht : T = em + ep)
    (hm : (em+a)^2 = em^2 + p2) (hp : (ep+b)^2 = ep^2 + p2)
    (hk : a+b ≠ 0) : em = (2*T*b + b^2 - a^2)/(2*(a+b)) := by
  simpa using paired_recoil_with_residual em ep T a b p2 p2 0 ht hm hp (by ring) hk

end ReciprocalSeam.ThresholdRecoil
