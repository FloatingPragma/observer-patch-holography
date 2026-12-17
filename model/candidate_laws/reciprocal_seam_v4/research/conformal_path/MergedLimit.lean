import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra of the merged chart in Section 20. The stationary projection,
refinement, measurements and Gaussian limits are separate arguments. -/
namespace ReciprocalSeamV4.MergedLimit

/-- One restricted bond in the dual lower bound. -/
theorem bond (u j r : ℝ) (allowed : r * u = u) :
    2 * u * j - (r * j)^2 ≤ u^2 := by
  have h : u * (r * j) = u * j := by
    calc
      _ = (r * u) * j := by ring
      _ = _ := by rw [allowed]
  nlinarith [sq_nonneg (u - r * j)]

/-- Dual optimization including the triangular to honeycomb length change. -/
theorem reciprocal (x y σ k : ℝ) (hp : 0 < σ) (hk : k^2 = 3) :
    3 / 2 * x^2 / σ - (k * x * y - σ * y^2 / 2) =
      (k * x - σ * y)^2 / (2 * σ) := by
  field_simp
  ring_nf
  rw [hk]

/-- Cost relative to the full honeycomb for the projected first-order trial. -/
noncomputable def trial (p q t : ℝ) : ℝ :=
  p - 2*t*p*q*(2/3) + t^2*p*q*(p*(2/3) + (q-p)*(2/3)^2)

theorem trial_cost (p q t : ℝ) (hs : p = 1 - q) :
    (1+q)*trial p q t - p^2 = 2*p*q/9 * ((1+q)*t - 3)^2 := by
  unfold trial
  rw [hs]
  ring

/-- No speed fitted from a wave enters this lower bound. -/
theorem iid_floor (s σ : ℝ) (hs : 0 < s) (hr : s * σ = 1)
    (ht : σ ≤ trial (225/256) (31/256) (768/287)) :
    73472/50625 ≤ s := by
  unfold trial at ht
  have h := mul_le_mul_of_nonneg_left ht hs.le
  rw [hr] at h
  norm_num at h
  linarith

/-- Exact centered difference of the imaginary part on a mode. -/
theorem centered (a b κ h ω : ℝ) (hw : h * ω = Real.sin b) :
    -κ * Real.sin (a - b) + κ * Real.sin (a + b) =
      2 * κ * h * ω * Real.cos a := by
  rw [Real.sin_sub, Real.sin_add, ← hw]
  ring

/-- Averaging neighbouring delays with weights (1,2,1)/4. -/
theorem blur (a b w : ℝ) (hw : w = 18*(1-Real.cos b)) :
    (Real.cos (a-b) + 2*Real.cos a + Real.cos (a+b))/4 =
      (1-w/36)*Real.cos a := by
  rw [Real.cos_sub, Real.cos_add, hw]
  ring

/-- Finite weight on the low band. The upper estimates on each part
of the filter and the lower estimate on its total are hypotheses. -/
theorem low_band (p low high : ℝ) (hl : low ≤ p)
    (hu : high ≤ (9/40)*(1-p))
    (hw : 507/1000 ≤ low+high) : 36/100 < p := by
  linarith

/-- A positive upper bound of order one over the width rules out
a uniform strictly positive frequency floor on the stated tests. -/
theorem soft (gap c R w : ℝ) (hR : 0 < R) (h : c < R * gap)
    (hu : R * w ≤ c) : w < gap :=
  (mul_lt_mul_iff_right₀ hR).mp (hu.trans_lt h)

assert_no_sorry bond
assert_no_sorry reciprocal
assert_no_sorry trial_cost
assert_no_sorry iid_floor
assert_no_sorry centered
assert_no_sorry blur
assert_no_sorry low_band
assert_no_sorry soft
end ReciprocalSeamV4.MergedLimit
