import ObserverPatchHolography.EinsteinBranch.RecordMass

namespace ReciprocalSeam.TwoDriveRecoil

/-- Eliminate the two absolute momenta using mass shells at two drives.
    The signed residuals bound the squared cp mismatch of the two legs at
    each drive; exact closed two-body releases in their rest frame have zero. -/
theorem two_drive_rest_energies (em ep a b c d pm1 pp1 pm2 pp2 r s : ℝ)
    (ham : (em+a)^2 = em^2 + pm1) (hbp : (ep+b)^2 = ep^2 + pp1)
    (hcm : (em+c)^2 = em^2 + pm2) (hdp : (ep+d)^2 = ep^2 + pp2)
    (hr : r = pm1 - pp1) (hs : s = pm2 - pp2) (hd : b*c-a*d ≠ 0) :
    em = (b*(d^2-c^2+s)-d*(b^2-a^2+r))/(2*(b*c-a*d)) ∧
    ep = (a*(d^2-c^2+s)-c*(b^2-a^2+r))/(2*(b*c-a*d)) := by
  have h1 : 2*a*em-2*b*ep = b^2-a^2+r := by
    rw [hr]
    linear_combination ham-hbp
  have h2 : 2*c*em-2*d*ep = d^2-c^2+s := by
    rw [hs]
    linear_combination hcm-hdp
  constructor
  · apply (eq_div_iff (mul_ne_zero (by norm_num) hd)).2
    linear_combination b*h2-d*h1
  · apply (eq_div_iff (mul_ne_zero (by norm_num) hd)).2
    linear_combination a*h2-c*h1

/-- An equal stopping split at each drive is compatible with every common
    rest energy and appropriate unmeasured equal recoil momenta. -/
theorem equal_splits_compatible (e a c : ℝ) (he : 0 ≤ e) (ha : 0 < a) (hc : 0 < c) :
    ∃ p q : ℝ, 0 < p ∧ 0 < q ∧ (e+a)^2 = e^2+p ∧ (e+c)^2 = e^2+q := by
  exact ⟨a^2+2*e*a, c^2+2*e*c, by positivity, by positivity, by ring, by ring⟩

end ReciprocalSeam.TwoDriveRecoil
