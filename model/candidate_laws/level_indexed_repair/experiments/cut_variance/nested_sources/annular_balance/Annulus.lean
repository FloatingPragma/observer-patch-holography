import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Three rest-frame ball surveys on the same weak static reference.
The radius, physical source, common gain and entropy calibration are physical
hypotheses. A signed source increment may have either sign at each location. -/
namespace OPH.AnnularEntropy

noncomputable def ball (r d : ℝ) := max 0 ((r^2-d^2)/(2*r))
noncomputable def innerGain (a b c : ℝ) := a*(c^2-b^2)/(b*(c^2-a^2))
noncomputable def outerGain (a b c : ℝ) := c*(b^2-a^2)/(b*(c^2-a^2))
noncomputable def contrast (a b c d : ℝ) :=
  innerGain a b c * ball a d + outerGain a b c * ball c d - ball b d
noncomputable def peak (a b c : ℝ) :=
  (b^2-a^2)*(c^2-b^2)/(2*b*(c^2-a^2))

private theorem sq_gap {x y : ℝ} (hx : 0 < x) (hxy : x < y) : 0 < y^2-x^2 := by
  nlinarith only [mul_pos (sub_pos.mpr hxy) (show 0 < y+x by linarith)]

private theorem inside {r d : ℝ} (hr : 0 < r) (hd : 0 ≤ d) (h : d ≤ r) :
    ball r d = (r^2-d^2)/(2*r) := by
  apply max_eq_right
  exact div_nonneg (by nlinarith only [mul_self_le_mul_self hd h]) (by positivity)

private theorem outside {r d : ℝ} (hr : 0 < r) (h : r ≤ d) : ball r d = 0 := by
  apply max_eq_left
  exact div_nonpos_of_nonpos_of_nonneg
    (by nlinarith only [mul_self_le_mul_self hr.le h]) (by positivity)

/-- The contrast vanishes throughout the common interior and beyond the last ball. -/
theorem off_annulus {a b c d : ℝ} (ha : 0 < a) (hab : a < b)
    (hbc : b < c) (hd : 0 ≤ d) (hout : d ≤ a ∨ c ≤ d) :
    contrast a b c d = 0 := by
  have hb := ha.trans hab
  have hc := hb.trans hbc
  have hg := sq_gap ha (hab.trans hbc)
  unfold contrast
  rcases hout with h | h
  · rw [inside ha hd h, inside hb hd (h.trans hab.le), inside hc hd ((h.trans hab.le).trans hbc.le)]
    unfold innerGain outerGain
    field_simp [ha.ne', hb.ne', hc.ne', hg.ne']
    ring
  · rw [outside ha ((hab.trans hbc).le.trans h), outside hb (hbc.le.trans h), outside hc h]
    ring

private theorem rising {a b c d : ℝ} (ha : 0 < a) (hab : a < b)
    (hbc : b < c) (had : a ≤ d) (hdb : d ≤ b) :
    contrast a b c d = (d^2-a^2)*(c^2-b^2)/(2*b*(c^2-a^2)) := by
  have hb := ha.trans hab
  have hc := hb.trans hbc
  have hd := ha.le.trans had
  have hg := sq_gap ha (hab.trans hbc)
  unfold contrast
  rw [outside ha had, inside hb hd hdb, inside hc hd (hdb.trans hbc.le)]
  unfold outerGain
  simp only [mul_zero, zero_add]
  field_simp [hb.ne', hc.ne', hg.ne']
  ring

private theorem falling {a b c d : ℝ} (ha : 0 < a) (hab : a < b)
    (hbc : b < c) (hbd : b ≤ d) (hdc : d ≤ c) :
    contrast a b c d = (b^2-a^2)*(c^2-d^2)/(2*b*(c^2-a^2)) := by
  have hb := ha.trans hab
  have hc := hb.trans hbc
  have hg := sq_gap ha (hab.trans hbc)
  unfold contrast
  rw [outside ha (hab.le.trans hbd), outside hb hbd, inside hc (hb.le.trans hbd) hdc]
  unfold outerGain
  simp only [mul_zero, zero_add, sub_zero]
  field_simp [hb.ne', hc.ne', hg.ne']

/-- The maximum is attained at the middle radius. -/
theorem attained {a b c : ℝ} (ha : 0 < a) (hab : a < b) (hbc : b < c) :
    contrast a b c b = peak a b c := rising ha hab hbc hab.le le_rfl

theorem kernel_bounds {a b c d : ℝ} (ha : 0 < a) (hab : a < b)
    (hbc : b < c) (hd : 0 ≤ d) :
    0 ≤ contrast a b c d ∧ contrast a b c d ≤ peak a b c := by
  have hb := ha.trans hab
  have ga := sq_gap ha hab
  have gb := sq_gap hb hbc
  have gc := sq_gap ha (hab.trans hbc)
  have den : 0 ≤ 2*b*(c^2-a^2) := by positivity
  unfold peak
  by_cases hout : d ≤ a ∨ c ≤ d
  · rw [off_annulus ha hab hbc hd hout]
    exact ⟨le_rfl, by positivity⟩
  push Not at hout
  obtain ⟨had, hdc⟩ := hout
  by_cases hdb : d ≤ b
  · rw [rising ha hab hbc had.le hdb]
    constructor
    · exact div_nonneg (mul_nonneg (sq_gap ha had).le gb.le) den
    · apply div_le_div_of_nonneg_right _ den
      apply mul_le_mul_of_nonneg_right _ gb.le
      nlinarith only [mul_self_le_mul_self hd hdb]
  · have hbd := le_of_not_ge hdb
    rw [falling ha hab hbc hbd hdc.le]
    constructor
    · exact div_nonneg (mul_nonneg ga.le (sq_gap (ha.trans had) hdc).le) den
    · apply div_le_div_of_nonneg_right _ den
      apply mul_le_mul_of_nonneg_left _ ga.le
      nlinarith only [mul_self_le_mul_self hb.le hbd]

/-- The negative part of the signed change on the open annulus only. -/
noncomputable def annularLoss (a c d m : ℝ) :=
  if a < d ∧ d < c then max 0 (-m) else 0

/-- The observable mid-ball excess bounds negative annular source, allowing
an independently bounded contrast error. Source increments include the common
positive gain and volume weights. No assumptions on angular symmetry or sign. -/
theorem loss_bound {ι : Type*} (s : Finset ι) (r m : ι → ℝ)
    {a b c spike err : ℝ} (ha : 0 < a) (hab : a < b) (hbc : b < c)
    (hr : ∀ i ∈ s, 0 ≤ r i)
    (readout : spike ≤ (∑ i ∈ s, -(contrast a b c (r i)) * m i) + err) :
    spike - err ≤ peak a b c * ∑ i ∈ s, annularLoss a c (r i) (m i) := by
  have point (i : ι) (hi : i ∈ s) :
      -(contrast a b c (r i)) * m i ≤
        peak a b c * annularLoss a c (r i) (m i) := by
    unfold annularLoss
    by_cases h : a < r i ∧ r i < c
    · rw [if_pos h, neg_mul, ← mul_neg]
      obtain ⟨hl, hu⟩ := kernel_bounds ha hab hbc (hr i hi)
      calc
        _ ≤ contrast a b c (r i) * max 0 (-(m i)) :=
          mul_le_mul_of_nonneg_left (le_max_right _ _) hl
        _ ≤ _ := mul_le_mul_of_nonneg_right hu (le_max_left _ _)
    · have outsideBand : r i ≤ a ∨ c ≤ r i := by
        by_cases hx : a < r i
        · exact Or.inr (le_of_not_gt (fun hy => h ⟨hx,hy⟩))
        · exact Or.inl (le_of_not_gt hx)
      rw [if_neg h, off_annulus ha hab hbc (hr i hi) outsideBand]
      simp
  rw [Finset.mul_sum]
  exact (sub_le_iff_le_add.mpr readout).trans (Finset.sum_le_sum point)

/-- Positive outer-ball coefficients have sum at most one, independently of spacing. -/
theorem gain_bounds {a b c : ℝ} (ha : 0 < a) (hab : a < b) (hbc : b < c) :
    0 ≤ innerGain a b c ∧ 0 ≤ outerGain a b c ∧ innerGain a b c + outerGain a b c ≤ 1 := by
  have hb := ha.trans hab
  have hc := hb.trans hbc
  have ga := sq_gap ha hab
  have gb := sq_gap hb hbc
  have gc := sq_gap ha (hab.trans hbc)
  unfold innerGain outerGain
  refine ⟨by positivity, by positivity, ?_⟩
  rw [← add_div, div_le_iff₀ (mul_pos hb gc)]
  nlinarith only [mul_nonneg (mul_nonneg (sub_nonneg.mpr hab.le) (sub_nonneg.mpr hbc.le))
    (sub_nonneg.mpr (hab.trans hbc).le)]

noncomputable def survey {ι : Type*} (s : Finset ι) (r m : ι → ℝ) (R : ℝ) :=
  ∑ i ∈ s, ball R (r i) * m i

private theorem survey_contrast {ι : Type*} (s : Finset ι) (r m : ι → ℝ) (a b c : ℝ) :
    survey s r m b - innerGain a b c * survey s r m a - outerGain a b c * survey s r m c =
    ∑ i ∈ s, -(contrast a b c (r i)) * m i := by
  unfold survey contrast
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i hi
  ring

/-- Two zero readings surround a middle excess. With common per-aperture
tolerance ε, signed loss is forced as soon as the excess exceeds 2ε. -/
theorem measured_spike {ι : Type*} (s : Finset ι) (r m : ι → ℝ)
    {a b c spike ε : ℝ} (ha : 0 < a) (hab : a < b) (hbc : b < c)
    (hr : ∀ i ∈ s, 0 ≤ r i)
    (small : |survey s r m a| ≤ ε) (middle : |spike - survey s r m b| ≤ ε)
    (large : |survey s r m c| ≤ ε) :
    spike - 2*ε ≤ peak a b c * ∑ i ∈ s, annularLoss a c (r i) (m i) := by
  apply loss_bound s r m ha hab hbc hr
  rw [← survey_contrast]
  obtain ⟨hu, hv, huv⟩ := gain_bounds ha hab hbc
  have he : 0 ≤ ε := (abs_nonneg _).trans small
  have hu' := mul_le_mul_of_nonneg_left (abs_le.mp small).2 hu
  have hv' := mul_le_mul_of_nonneg_left (abs_le.mp large).2 hv
  have both := mul_le_mul_of_nonneg_right huv he
  rw [add_mul, one_mul] at both
  linarith only [hu', hv', both, (abs_le.mp middle).2]

/-- The thickness alone bounds the peak, without a length assigned to the
middle cut. The factor 1/4 is approached by a thin centered annulus. -/
theorem peak_from_thickness {a b c : ℝ} (ha : 0 < a) (hab : a < b) (hbc : b < c) :
    peak a b c ≤ (c-a)/4 := by
  have hb := ha.trans hab
  have hc := hb.trans hbc
  have gc := sq_gap ha (hab.trans hbc)
  unfold peak
  apply (div_le_iff₀ (show 0 < 2*b*(c^2-a^2) by positivity)).2
  nlinarith only [mul_nonneg (mul_nonneg hb.le (add_nonneg hc.le ha.le))
    (sq_nonneg ((b-a)-(c-b))), sq_nonneg ((b-a)*(c-b))]

theorem loss_from_thickness {ι : Type*} (s : Finset ι) (r m : ι → ℝ)
    {a b c spike ε : ℝ} (ha : 0 < a) (hab : a < b) (hbc : b < c)
    (hr : ∀ i ∈ s, 0 ≤ r i)
    (small : |survey s r m a| ≤ ε) (middle : |spike - survey s r m b| ≤ ε)
    (large : |survey s r m c| ≤ ε) :
    4*(spike-2*ε) ≤ (c-a)*∑ i ∈ s, annularLoss a c (r i) (m i) := by
  have measured := measured_spike s r m ha hab hbc hr small middle large
  have nonneg : 0 ≤ ∑ i ∈ s, annularLoss a c (r i) (m i) := by
    apply Finset.sum_nonneg
    intro i hi
    unfold annularLoss
    split
    · exact le_max_left _ _
    · exact le_rfl
  have cap := mul_le_mul_of_nonneg_right (peak_from_thickness ha hab hbc) nonneg
  linarith only [measured, cap]

/-- At three distinct radii a constant positive entropy slope also exceeds
the interpolated endpoint slopes. The margin can become small for a thin band. -/
theorem gain_gap {a b c : ℝ} (ha : 0 < a) (hab : a < b) (hbc : b < c) :
    1 - innerGain a b c - outerGain a b c =
      (b-a)*(c-b)/(b*(a+c)) ∧ 0 < 1-innerGain a b c-outerGain a b c := by
  have hb := ha.trans hab
  have hc := hb.trans hbc
  have gc := sq_gap ha (hab.trans hbc)
  have hs : 0 < a+c := by positivity
  have eq : 1-innerGain a b c-outerGain a b c =
      (b-a)*(c-b)/(b*(a+c)) := by
    unfold innerGain outerGain
    field_simp [hb.ne', gc.ne', hs.ne']
    ring
  refine ⟨eq, ?_⟩
  rw [eq]
  exact div_pos (mul_pos (sub_pos.mpr hab) (sub_pos.mpr hbc)) (mul_pos hb hs)

/-- Arbitrary observed slopes, possibly unequal per-cut measurement errors. -/
theorem observed_contrast {ι : Type*} (s : Finset ι) (r m : ι → ℝ)
    {a b c x y z e₁ e₂ e₃ : ℝ} (ha : 0 < a) (hab : a < b) (hbc : b < c)
    (hr : ∀ i ∈ s, 0 ≤ r i) (small : |x-survey s r m a| ≤ e₁)
    (middle : |y-survey s r m b| ≤ e₂) (large : |z-survey s r m c| ≤ e₃) :
    (y-innerGain a b c*x-outerGain a b c*z)
      - (e₂+innerGain a b c*e₁+outerGain a b c*e₃) ≤
      peak a b c * ∑ i ∈ s, annularLoss a c (r i) (m i) := by
  apply loss_bound s r m ha hab hbc hr
  rw [← survey_contrast]
  obtain ⟨hu, hv, _⟩ := gain_bounds ha hab hbc
  have u := mul_le_mul_of_nonneg_left (abs_le.mp small).1 hu
  have v := mul_le_mul_of_nonneg_left (abs_le.mp large).1 hv
  linarith only [u, v, (abs_le.mp middle).2]

assert_no_sorry gain_gap
assert_no_sorry observed_contrast
assert_no_sorry off_annulus
assert_no_sorry attained
assert_no_sorry kernel_bounds
assert_no_sorry loss_bound
assert_no_sorry measured_spike
assert_no_sorry loss_from_thickness

end OPH.AnnularEntropy
