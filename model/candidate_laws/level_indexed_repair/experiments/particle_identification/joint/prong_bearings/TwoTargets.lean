import Mathlib.Tactic

/-! A common transverse stretch multiplies both fitted coefficients by c.
The two targets are at rest; the incoming energy and mass are matched. -/
namespace OPH.ProngBearings.TwoTargets

noncomputable def rawH (c E M : ℝ) := 2*c*M/(E+M)
noncomputable def rawF (c E p M : ℝ) := c*(1-p^2/(E+M)^2)
noncomputable def invariant (h f : ℝ) := (f-h)/h^2
noncomputable def shape (c E μ h : ℝ) := ((μ/E)^2*(2*c/h-1)^2-1)/(4*c)

theorem rawInvariant {c E M μ p : ℝ} (hc : 0 < c) (he : 0 < E) (hm : 0 < M)
    (shell : E^2 = p^2+μ^2) :
    invariant (rawH c E M) (rawF c E p M) = (μ^2/M^2-1)/(4*c) := by
  rw [show μ^2 = E^2-p^2 by linarith only [shell]]
  unfold invariant rawH rawF
  field_simp [hc.ne', hm.ne', (add_pos he hm).ne']
  ring

theorem targetRatio {c E M : ℝ} (hc : 0 < c) (_he : 0 < E) (hm : 0 < M) :
    2*c/rawH c E M-1 = E/M := by
  unfold rawH
  field_simp [hc.ne', hm.ne', (add_pos _he hm).ne']
  ring

theorem measuredShape {c E M μ p : ℝ} (hc : 0 < c) (he : 0 < E) (hm : 0 < M)
    (shell : E^2 = p^2+μ^2) :
    invariant (rawH c E M) (rawF c E p M) = shape c E μ (rawH c E M) := by
  rw [rawInvariant hc he hm shell, shape, targetRatio hc he hm]
  field_simp [hc.ne', he.ne', hm.ne']

theorem physicalRange {c E M : ℝ} (hc : 0 < c) (he : 0 < E) (hm : 0 < M) :
    0 < rawH c E M ∧ rawH c E M < 2*c := by
  unfold rawH
  constructor
  · positivity
  · apply (div_lt_iff₀ (add_pos he hm)).mpr
    nlinarith only [mul_pos hc he]

theorem difference {c E μ a b : ℝ} (hc : 0 < c) (he : 0 < E)
    (ha : 0 < a) (hb : 0 < b) :
    shape c E μ a - shape c E μ b =
    (μ/E)^2*(1/a-1/b)*(c*(1/a+1/b)-1) := by
  unfold shape
  field_simp [hc.ne', he.ne', ha.ne', hb.ne']
  ring

/-- A bound independent of the unknown stretch, using the larger target's
    physical h < 2c. An experimentally bounded difference bounds (μ/E)². -/
theorem lowerBound {c E μ a b : ℝ} (hc : 0 < c) (he : 0 < E)
    (ha : 0 < a) (hab : a < b) (hb : b ≤ 2*c) :
    (μ/E)^2 * (b/2) * (1/a-1/b)^2 ≤ shape c E μ a - shape c E μ b := by
  have hbpos := ha.trans hab
  have hd : 0 < 1/a-1/b := sub_pos.mpr ((one_div_lt_one_div_of_lt ha hab))
  have hs : 0 ≤ 1/a+1/b := by positivity
  have hfloor : (b/2)*(1/a-1/b) ≤ c*(1/a+1/b)-1 := by
    have hcancel : b*(1/b) = 1 := by field_simp
    nlinarith only [hcancel, mul_nonneg (show 0 ≤ c-b/2 by linarith only [hb]) hs]
  rw [difference hc he ha hbpos]
  have hscaled := mul_le_mul_of_nonneg_left hfloor (mul_nonneg (sq_nonneg (μ/E)) hd.le)
  linarith only [hscaled]

/-- Equal measured invariants on distinct positive shapes force zero incident
    mass; their common negative value fixes the previously arbitrary stretch. -/
theorem zeroAndScale {c E μ a b : ℝ} (hc : 0 < c) (he : 0 < E)
    (ha : 0 < a) (hab : a < b) (hb : b ≤ 2*c)
    (same : shape c E μ a = shape c E μ b) :
    μ = 0 ∧ c = -1/(4*shape c E μ a) := by
  have hbound := lowerBound (μ:=μ) hc he ha hab hb
  rw [same, sub_self] at hbound
  have hd : 0 < 1/a-1/b := sub_pos.mpr (one_div_lt_one_div_of_lt ha hab)
  have hm : μ = 0 := by
    by_contra h
    have hpos := mul_pos (mul_pos (sq_pos_of_ne_zero (div_ne_zero h he.ne'))
      (show 0 < b/2 by linarith)) (sq_pos_of_pos hd)
    exact (not_lt_of_ge hbound) hpos
  refine ⟨hm, ?_⟩
  subst μ
  simp only [shape, zero_div, zero_pow (by decide : 2 ≠ 0), zero_mul, zero_sub]
  field_simp [hc.ne']

/-- Direct certificate for the actual raw coefficient pairs. -/
theorem equalMeasuredInvariants {c E μ p M N : ℝ}
    (hc : 0 < c) (he : 0 < E) (hm : 0 < M) (hn : 0 < N)
    (shell : E^2 = p^2+μ^2) (distinct : rawH c E M < rawH c E N)
    (same : invariant (rawH c E M) (rawF c E p M) =
      invariant (rawH c E N) (rawF c E p N)) :
    μ = 0 ∧ c = -1/(4*invariant (rawH c E M) (rawF c E p M)) := by
  rw [measuredShape hc he hm shell, measuredShape hc he hn shell] at same
  rw [measuredShape hc he hm shell]
  exact zeroAndScale hc he (physicalRange hc he hm).1 distinct
    (physicalRange hc he hn).2.le same

/-- Distinct h values cannot result from equal rest-target masses on this
    common energy and scale. No reference in units of absolute mass enters. -/
theorem distinctTargets {c E M N : ℝ} (h : rawH c E M ≠ rawH c E N) : M ≠ N :=
  fun same => h (congrArg (rawH c E) same)

/-- Relative target mass once the common stretch is known. -/
theorem relativeMass {c E M N : ℝ} (hc : 0 < c) (he : 0 < E)
    (hm : 0 < M) (hn : 0 < N) :
    M/N = (2*c/rawH c E N-1)/(2*c/rawH c E M-1) := by
  rw [targetRatio hc he hm, targetRatio hc he hn]
  field_simp [he.ne', hm.ne', hn.ne']

end OPH.ProngBearings.TwoTargets
