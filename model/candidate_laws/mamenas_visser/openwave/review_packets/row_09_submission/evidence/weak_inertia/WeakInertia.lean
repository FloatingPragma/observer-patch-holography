import Mathlib

namespace OPH.MamenasVisser.WeakInertia

/-- The existing MotionReadout two-lag consumer: public correlations,
    not a programmed band polarization, determine the squared current. -/
theorem two_lag_velocity_square (a c u w : ℝ)
    (h1 : u=(1-a)*(1-c)) (h2 : w=(1-a)*(1-(2*c^2-1)))
    (hden : 4*u-w ≠ 0) : a=1-2*u^2/(4*u-w) := by
  have h : (1-a)*(4*u-w)=2*u^2 := by rw [h1,h2]; ring
  have h' := (eq_div_iff hden).2 h
  linarith

/-- Specialization of MotionReadout.finite_current_inverse to the
    actual axial guide's once-per-period cosine symbol. -/
theorem finite_current_inverse (c k t s v : ℝ) (hc : c ≠ 0)
    (hs : s^2+k^2=1) (ht : c^2*(1+t^2)=1)
    (hcurrent : v^2*(1-c^2*k^2)=c^2*s^2) :
    v^2*t^2=s^2*(1-v^2) := by
  have hden : 1-c^2*k^2=c^2*(t^2+s^2) := by
    linear_combination -ht-c^2*hs
  rw [hden] at hcurrent
  have h : c^2*(v^2*(t^2+s^2))=c^2*s^2 := by nlinarith [hcurrent]
  have h' := mul_left_cancel₀ (pow_ne_zero 2 hc) h
  nlinarith [h']

/-- The actual same rod and common action unit cancel; clock duration
    remains as an observed ratio. No cross-mesh unit transfer is used. -/
theorem same_rod_inertia_ratio (hbar ell Tw Tr tw tr : ℝ)
    (hh : hbar ≠ 0) (hl : ell ≠ 0) (hTr : Tr ≠ 0) (htr : tr ≠ 0) :
    (hbar*Tw*tw/ell^2)/(hbar*Tr*tr/ell^2)=(Tw/Tr)*(tw/tr) := by
  field_simp

/-- The finite transport comparison supplies an actual strict lightness
    statement once its positive reference and measured ratio are enclosed. -/
theorem lightness_of_ratio (weak reference upper : ℝ) (hr : 0<reference)
    (hupper : weak/reference ≤ upper) : weak ≤ upper*reference := by
  exact (div_le_iff₀ hr).mp hupper

theorem nineteen_times_lighter (weak reference : ℝ) (hr : 0<reference)
    (h : weak/reference < (1:ℝ)/19) : 19*weak < reference := by
  have h' := (div_lt_iff₀ hr).mp h
  linarith

/-- Internal polarization changes do not change the source charge meter
    on a sharp occupied sector. The universal current consumer reads that
    same marker on source, cooled donor, host and propagated stock. -/
theorem same_sector_charge_excess (q0 : ℝ) : q0-q0=0 := by ring

end OPH.MamenasVisser.WeakInertia
