import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Signed changes of mass on finitely many spherical shells. Each interval is
averaged uniformly in squared radius. The physical readings must refer to the
same reference, calibration, source and three proper radii. -/
namespace OPH.AnnularShellSurvey

/-- Length above threshold x and below the upper endpoint y. -/
noncomputable def above (y x : ℝ) := max 0 (y-x)

/-- Fraction of the squared-radius interval [lo,hi] enclosing the source at x. -/
noncomputable def fraction (lo hi x : ℝ) := (above hi x - above lo x)/(hi-lo)

theorem clipped_fraction (lo hi x : ℝ) (h : lo < hi) :
    fraction lo hi x =
      if x ≤ lo then 1 else if x ≤ hi then (hi-x)/(hi-lo) else 0 := by
  unfold fraction above
  by_cases hl : x ≤ lo
  · rw [if_pos hl, max_eq_right (sub_nonneg.mpr (hl.trans h.le)),
      max_eq_right (sub_nonneg.mpr hl)]
    apply (div_eq_iff (sub_ne_zero.mpr h.ne')).mpr
    ring
  · rw [if_neg hl, max_eq_left (sub_nonpos.mpr (le_of_not_ge hl))]
    by_cases hh : x ≤ hi
    · simp [hh]
    · simp [hh, max_eq_left (sub_nonpos.mpr (le_of_not_ge hh))]

noncomputable def weight (r d : ℝ) := above (r^2) (d^2)/(2*r)
noncomputable def innerGain (a b c : ℝ) := a*(c^2-b^2)/(b*(c^2-a^2))
noncomputable def outerGain (a b c : ℝ) := c*(b^2-a^2)/(b*(c^2-a^2))
noncomputable def peak (a b c : ℝ) := (b^2-a^2)*(c^2-b^2)/(2*b*(c^2-a^2))

/-- The positive-part convention coincides with the ball used for the recorded
entropy contrast. -/
theorem weight_eq (r d : ℝ) (hr : 0 < r) : weight r d = max 0 ((r^2-d^2)/(2*r)) := by
  unfold weight above
  by_cases h : 0 ≤ r^2-d^2
  · rw [max_eq_right h, max_eq_right (div_nonneg h (by positivity))]
  · rw [max_eq_left (le_of_not_ge h), zero_div,
      max_eq_left (div_nonpos_of_nonpos_of_nonneg (le_of_not_ge h) (by positivity))]

private theorem sq_gap {x y : ℝ} (hx : 0 < x) (hxy : x < y) : 0 < y^2-x^2 := by
  nlinarith only [mul_pos (sub_pos.mpr hxy) (show 0 < y+x by linarith)]

/-- Per-shell identity, including shells on an endpoint. -/
theorem shell_identity (a b c d : ℝ) (ha : 0 < a) (hab : a < b) (hbc : b < c) :
    weight b d - innerGain a b c * weight a d - outerGain a b c * weight c d =
      peak a b c * (fraction (a^2) (b^2) (d^2) - fraction (b^2) (c^2) (d^2)) := by
  have hb := ha.trans hab
  have hc := hb.trans hbc
  have gab := sq_gap ha hab
  have gbc := sq_gap hb hbc
  have gac := sq_gap ha (hab.trans hbc)
  unfold weight innerGain outerGain peak fraction
  field_simp [ha.ne', hb.ne', hc.ne', gab.ne', gbc.ne', gac.ne']
  ring

noncomputable def volumeSurvey {ι : Type*} (s : Finset ι) (d m : ι → ℝ) (radius : ℝ) :=
  ∑ i ∈ s, weight radius (d i) * m i

/-- Mean enclosed mass on a radial interval with uniform squared-radius weight.
A shell's indicator contributes precisely the fraction proved above. -/
noncomputable def meanMass {ι : Type*} (s : Finset ι) (d m : ι → ℝ) (lo hi : ℝ) :=
  ∑ i ∈ s, fraction (lo^2) (hi^2) ((d i)^2) * m i

/-- A shell at any radius contributes its fraction of the squared-radius
band. A shell inside both balls contributes one and a shell outside both zero. -/
theorem band_fraction (a b d : ℝ) (ha : 0 < a) (hab : a < b) :
    (b^2-a^2) * fraction (a^2) (b^2) (d^2) = 2*(b*weight b d-a*weight a d) := by
  have hb := ha.trans hab
  have gab := sq_gap ha hab
  unfold fraction weight
  field_simp [ha.ne', hb.ne', gab.ne']

/-- Signed integrated changes of curvature are allowed at arbitrary radii.
There is no hypothesis that the inner or the outer ball encloses all sources. -/
theorem band_survey {ι : Type*} (s : Finset ι) (d m : ι → ℝ) (a b : ℝ)
    (ha : 0 < a) (hab : a < b) :
    (b^2-a^2) * meanMass s d m a b =
      2*(b*volumeSurvey s d m b-a*volumeSurvey s d m a) := by
  unfold meanMass volumeSurvey
  rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum,
      ← Finset.sum_sub_distrib, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i hi
  linear_combination (m i) * band_fraction a b (d i) ha hab

/-- If every nonzero signed source lies inside the first band endpoint,
its enclosed contribution is constant throughout that band. Sources on the
inner boundary are included. A zero-weight entry may be anywhere. -/
theorem compact_band {ι : Type*} (s : Finset ι) (d m : ι → ℝ) (a b : ℝ)
    (ha : 0 < a) (hab : a < b)
    (support : ∀ i ∈ s, m i ≠ 0 → 0 ≤ d i ∧ d i ≤ a) :
    meanMass s d m a b = ∑ i ∈ s, m i := by
  unfold meanMass
  apply Finset.sum_congr rfl
  intro i hi
  by_cases zero : m i = 0
  · simp [zero]
  · obtain ⟨hd, inside⟩ := support i hi zero
    have hsq : (d i)^2 ≤ a^2 := by
      nlinarith only [mul_nonneg (sub_nonneg.mpr inside) (add_nonneg ha.le hd)]
    rw [clipped_fraction _ _ _ (sub_pos.mp (sq_gap ha hab)), if_pos hsq, one_mul]

/-- The two exterior bands see the same total even when signed weights have
both signs and there is no common per-unit mass calibration. -/
theorem compact_bands {ι : Type*} (s : Finset ι) (d m : ι → ℝ) (a b c : ℝ)
    (ha : 0 < a) (hab : a < b) (hbc : b < c)
    (support : ∀ i ∈ s, m i ≠ 0 → 0 ≤ d i ∧ d i ≤ a) :
    meanMass s d m a b = ∑ i ∈ s, m i ∧ meanMass s d m b c = ∑ i ∈ s, m i := by
  refine ⟨compact_band s d m a b ha hab support, compact_band s d m b c (ha.trans hab) hbc ?_⟩
  intro i hi hm
  obtain ⟨hd, inside⟩ := support i hi hm
  exact ⟨hd, inside.trans hab.le⟩

theorem compact_conserved {ι : Type*} (s : Finset ι) (d m : ι → ℝ) (a b c : ℝ)
    (ha : 0 < a) (hab : a < b) (hbc : b < c)
    (support : ∀ i ∈ s, m i ≠ 0 → 0 ≤ d i ∧ d i ≤ a)
    (conserved : ∑ i ∈ s, m i = 0) :
    meanMass s d m a b = 0 ∧ meanMass s d m b c = 0 := by
  simpa [conserved] using compact_bands s d m a b c ha hab hbc support

/-- Two readings of a common compact source with fixed gain must lie
within twice the per-band error. Its amount need not be conserved. -/
theorem compact_error {ι : Type*} (s : Finset ι) (d m : ι → ℝ) (a b c gain I O ε : ℝ)
    (ha : 0 < a) (hab : a < b) (hbc : b < c)
    (support : ∀ i ∈ s, m i ≠ 0 → 0 ≤ d i ∧ d i ≤ a)
    (inner : |I - gain*meanMass s d m a b| ≤ ε)
    (outer : |O - gain*meanMass s d m b c| ≤ ε) : |I-O|/2 ≤ ε := by
  obtain ⟨inside, outside⟩ := compact_bands s d m a b c ha hab hbc support
  rw [inside] at inner
  rw [outside] at outer
  have bound : |I-O| ≤ 2*ε := abs_le.mpr
    ⟨by linarith only [(abs_le.mp inner).1, (abs_le.mp outer).2],
     by linarith only [(abs_le.mp inner).2, (abs_le.mp outer).1]⟩
  linarith only [bound]

/-- A slow-motion reading and a light reading are averaged on the same band.
Their combination measures spatial curvature with scale c_light²/(8π).
The independently calibrated endpoint entropy densities may differ. -/
theorem band_spatial {ι : Type*} (s : Finset ι) (d m : ι → ℝ) (a b : ℝ)
    (ha : 0 < a) (hab : a < b) (ηa ηb : ℝ) (haη : 0 < ηa) (hbη : 0 < ηb)
    (sa sb ea eb scale lens motion : ℝ)
    (small : sa = ηa * volumeSurvey s d m a + ea)
    (large : sb = ηb * volumeSurvey s d m b + eb)
    (spatial : 2*lens-motion = scale * meanMass s d m a b) :
    2*lens-motion = 2*scale*(b*((sb-eb)/ηb)-a*((sa-ea)/ηa))/(b^2-a^2) := by
  rw [small, large, add_sub_cancel_right, add_sub_cancel_right, spatial]
  field_simp [haη.ne', hbη.ne', (sq_gap ha hab).ne']
  linear_combination scale * band_survey s d m a b ha hab

theorem finite_shells {ι : Type*} (s : Finset ι) (d m : ι → ℝ) (a b c : ℝ)
    (ha : 0 < a) (hab : a < b) (hbc : b < c) :
    volumeSurvey s d m b - innerGain a b c * volumeSurvey s d m a
      - outerGain a b c * volumeSurvey s d m c =
      peak a b c * (meanMass s d m a b - meanMass s d m b c) := by
  unfold volumeSurvey meanMass
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib,
      ← Finset.sum_sub_distrib, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i hi
  linear_combination (m i) * shell_identity a b c (d i) ha hab hbc

/-- X and Y are independent observer readings of r² times inward acceleration
averaged on the inner and outer intervals. The two Gauss comparisons are the
physical premises. The conversion C and all apertures must be fixed in advance. -/
theorem joint_reading {ι : Type*} (s : Finset ι) (d m : ι → ℝ) (a b c C G : ℝ)
    (ha : 0 < a) (hab : a < b) (hbc : b < c) (hG : 0 < G)
    (sa sb sc ea eb ec X Y : ℝ)
    (small : sa = C * volumeSurvey s d m a + ea)
    (middle : sb = C * volumeSurvey s d m b + eb)
    (large : sc = C * volumeSurvey s d m c + ec)
    (innerGauss : X = G * meanMass s d m a b)
    (outerGauss : Y = G * meanMass s d m b c) :
    sb - innerGain a b c * sa - outerGain a b c * sc
      - (eb - innerGain a b c * ea - outerGain a b c * ec) =
      C * peak a b c / G * (X-Y) := by
  rw [small, middle, large, innerGauss, outerGauss, ← mul_sub]
  rw [div_mul_eq_mul_div, mul_comm G, ← mul_assoc, mul_div_cancel_right₀ _ hG.ne']
  linear_combination C * finite_shells s d m a b c ha hab hbc

/-- Independent two-potential version. Here m is the shell's integrated change
in spatial Einstein curvature, scale is c_light²/(8π), and η is entropy per
physical area. Motion measures the temporal potential; shear measures the
mean of temporal and spatial potentials. Their combination measures the spatial
one even with slip. The statements identifying the instruments are hypotheses. -/
theorem joint_spatial {ι : Type*} (s : Finset ι) (d m : ι → ℝ) (a b c η scale : ℝ)
    (ha : 0 < a) (hab : a < b) (hbc : b < c) (hs : 0 < scale)
    (sa sb sc ea eb ec lensI lensO motionI motionO : ℝ)
    (small : sa = η * volumeSurvey s d m a + ea)
    (middle : sb = η * volumeSurvey s d m b + eb)
    (large : sc = η * volumeSurvey s d m c + ec)
    (innerSpatial : 2*lensI-motionI = scale * meanMass s d m a b)
    (outerSpatial : 2*lensO-motionO = scale * meanMass s d m b c) :
    sb - innerGain a b c * sa - outerGain a b c * sc
      - (eb - innerGain a b c * ea - outerGain a b c * ec) =
      η * peak a b c / scale * (2*(lensI-lensO) - (motionI-motionO)) := by
  rw [show 2*(lensI-lensO) - (motionI-motionO) = (2*lensI-motionI) - (2*lensO-motionO) by ring]
  exact joint_reading s d m a b c η scale ha hab hbc hs sa sb sc ea eb ec
    (2*lensI-motionI) (2*lensO-motionO) small middle large innerSpatial outerSpatial

/-- Cross-opening test at common reference radii and entropy calibration. The
first survey has slopes (0,h,0), the second (h,h,h); E is the combined
calibration residual. This identity does not divide by a measured contrast. -/
theorem two_openings (A Q₁ Q₂ h u v E₁ E₂ : ℝ)
    (first : A * Q₁ = h - E₁) (second : A * Q₂ = h - u*h - v*h - E₂) :
    A * (Q₂ - (1-u-v)*Q₁) = (1-u-v)*E₁ - E₂ := by
  linear_combination second - (1-u-v) * first

/-- Within one opening, the three backgrounds have fixed calibrated responses.
The signed residual tests the addition without dividing by a small signal. -/
theorem background_sum (A q₁ q₅ q₇ h v e₁ e₅ e₇ : ℝ)
    (one : A*q₁ = (1-v)*h - e₁) (five : A*q₅ = -v*h - e₅)
    (seven : A*q₇ = h - e₇) : A*(q₁-q₅-q₇) = -e₁+e₅+e₇ := by
  linear_combination one - five - seven

/-- On the second opening every background has the same entropy contrast H.
The residual of the prediction D = -q₇ compares only the first two rows. -/
theorem background_equal (A q₁ q₅ q₇ H e₁ e₅ : ℝ)
    (one : A*q₁ = H - e₁) (five : A*q₅ = H - e₅) :
    A*((q₁-q₅-q₇)+q₇) = e₅-e₁ := by
  linear_combination one - five

assert_no_sorry background_sum
assert_no_sorry background_equal

assert_no_sorry two_openings

assert_no_sorry clipped_fraction
assert_no_sorry weight_eq
assert_no_sorry band_fraction
assert_no_sorry compact_band
assert_no_sorry compact_bands
assert_no_sorry compact_conserved
assert_no_sorry compact_error
assert_no_sorry band_survey
assert_no_sorry band_spatial
assert_no_sorry shell_identity
assert_no_sorry finite_shells
assert_no_sorry joint_reading
assert_no_sorry joint_spatial

end OPH.AnnularShellSurvey
