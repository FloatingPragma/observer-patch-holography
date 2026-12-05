import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.RadialClockRuler

/-- The ratio of radial echo kernels for two baseline lapse values increases
with the squared receiver clock ratio. The positive ratio is squared in
the kernel. This is the pointwise inequality used in the integral proof. -/
theorem ordered_kernel_factor {k₁ k₂ v w : ℝ} (ordered : k₁ < k₂)
    (farther : v < w) (nearStatic : 0 < 1 - k₂*v) (farStatic : 0 < 1 - k₂*w) :
    (1 - k₁*v) / (1 - k₂*v) < (1 - k₁*w) / (1 - k₂*w) := by
  apply (div_lt_div_iff₀ nearStatic farStatic).2
  have prod := mul_pos (sub_pos.mpr ordered) (sub_pos.mpr farther)
  linarith only [show
    (1 - k₁*w)*(1 - k₂*v) - (1 - k₁*v)*(1 - k₂*w) = (k₂-k₁)*(w-v) by ring, prod]

open Set MeasureTheory intervalIntegral

/-- Weighting a positive integrand by a positive strictly increasing factor
increases the far-to-near integral ratio. -/
theorem ordered_echo_ratio {a b c : ℝ} {f weight : ℝ → ℝ}
    (hab : a < b) (hbc : b < c)
    (fc : ContinuousOn f (Icc a c)) (wc : ContinuousOn weight (Icc a c))
    (fp : ∀ x ∈ Icc a c, 0 < f x) (wp : ∀ x ∈ Icc a c, 0 < weight x)
    (ordered : StrictMonoOn weight (Icc a c)) :
    (∫ x in a..c, f x) / (∫ x in a..b, f x) <
      (∫ x in a..c, weight x * f x) / (∫ x in a..b, weight x * f x) := by
  let g : ℝ → ℝ := fun x => weight x * f x
  have gc : ContinuousOn g (Icc a c) := wc.mul fc
  have ha : a ∈ Icc a c := ⟨le_rfl, (hab.trans hbc).le⟩
  have hb : b ∈ Icc a c := ⟨hab.le, hbc.le⟩
  have hc : c ∈ Icc a c := ⟨(hab.trans hbc).le, le_rfl⟩
  have subL : Icc a b ⊆ Icc a c := fun _ h => ⟨h.1, h.2.trans hbc.le⟩
  have subR : Icc b c ⊆ Icc a c := fun _ h => ⟨hab.le.trans h.1, h.2⟩
  have left :
      (∫ x in a..b, g x) < weight b * (∫ x in a..b, f x) := by
    rw [← intervalIntegral.integral_const_mul]
    apply integral_lt_integral_of_continuousOn_of_le_of_exists_lt hab (gc.mono subL)
      ((continuousOn_const.mul fc).mono subL)
    · intro x hx
      have h := subL (Ioc_subset_Icc_self hx)
      exact mul_le_mul_of_nonneg_right (ordered.monotoneOn h hb hx.2) (fp _ h).le
    · exact ⟨a, ⟨le_rfl, hab.le⟩, mul_lt_mul_of_pos_right (ordered ha hb hab) (fp _ ha)⟩
  have right :
      weight b * (∫ x in b..c, f x) < (∫ x in b..c, g x) := by
    rw [← intervalIntegral.integral_const_mul]
    apply integral_lt_integral_of_continuousOn_of_le_of_exists_lt hbc
      ((continuousOn_const.mul fc).mono subR) (gc.mono subR)
    · intro x hx
      have h := subR (Ioc_subset_Icc_self hx)
      exact mul_le_mul_of_nonneg_right (ordered.monotoneOn hb h hx.1.le) (fp _ h).le
    · exact ⟨c, ⟨hbc.le, le_rfl⟩, mul_lt_mul_of_pos_right (ordered hb hc hbc) (fp _ hc)⟩
  have lf : 0 < ∫ x in a..b, f x :=
    integral_pos hab (fc.mono subL)
      (fun x h => (fp x (subL (Ioc_subset_Icc_self h))).le)
      ⟨a, ⟨le_rfl, hab.le⟩, fp a ha⟩
  have rf : 0 ≤ ∫ x in b..c, f x :=
    integral_nonneg hbc.le (fun x h => (fp x (subR h)).le)
  have lg : 0 < ∫ x in a..b, g x :=
    integral_pos hab (gc.mono subL)
      (fun x h => let hx := subL (Ioc_subset_Icc_self h)
                  (mul_pos (wp x hx) (fp x hx)).le)
      ⟨a, ⟨le_rfl, hab.le⟩, mul_pos (wp a ha) (fp a ha)⟩
  change (∫ x in a..c, f x) / (∫ x in a..b, f x) <
    (∫ x in a..c, g x) / (∫ x in a..b, g x)
  apply (div_lt_div_iff₀ lf lg).2
  rw [← integral_add_adjacent_intervals
      ((fc.mono subL).intervalIntegrable_of_Icc hab.le)
      ((fc.mono subR).intervalIntegrable_of_Icc hbc.le),
      ← integral_add_adjacent_intervals
      ((gc.mono subL).intervalIntegrable_of_Icc hab.le)
      ((gc.mono subR).intervalIntegrable_of_Icc hbc.le)]
  have lo := mul_le_mul_of_nonneg_left left.le rf
  have hi := mul_lt_mul_of_pos_right right lf
  nlinarith only [lo, hi]

/-- Equal lapse readings at distinct surveyed radii in a Schwarzschild chart
can hold only at zero mass length. -/
theorem zero_of_equal_rate {a b μ : ℝ} (ha : 0 < a) (hb : 0 < b)
    (apart : a ≠ b) (equal : 1 - 2*μ/a = 1 - 2*μ/b) : μ = 0 := by
  have sub : 2*μ/a = 2*μ/b := by linarith only [equal]
  have cross := (div_eq_div_iff (ne_of_gt ha) (ne_of_gt hb)).mp sub
  have factor : (2*μ)*(b-a) = 0 := by linear_combination cross
  exact (mul_eq_zero.mp ((mul_eq_zero.mp factor).resolve_right
    (sub_ne_zero.mpr apart.symm))).resolve_left (by norm_num)

assert_no_sorry ordered_kernel_factor
assert_no_sorry ordered_echo_ratio
assert_no_sorry zero_of_equal_rate
end OPH.ReciprocalSeam.RadialClockRuler
