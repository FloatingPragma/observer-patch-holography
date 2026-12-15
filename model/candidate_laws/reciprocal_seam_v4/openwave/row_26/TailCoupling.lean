import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.TangentCone.Real
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Algebra of the normalized timelike tail. The response law, curvature
calibrations, common coefficients and detector remainder are hypotheses.
M₂ denotes the signed coefficient conventionally written M². -/

namespace ReciprocalSeam.TailCoupling

noncomputable section

def tail (M₂ ξ R : ℝ) : ℝ := M₂ + (ξ - 1/6) * R

variable {M₂ ξ R₀ R₁ ε₀ ε₁ : ℝ}

/-- Every coupling has a compensating mass coefficient at one curvature. -/
theorem one_curvature (M₂ ξ R : ℝ) :
    tail M₂ ξ R = 0 ↔ M₂ = -(ξ - 1/6) * R := by
  unfold tail
  constructor <;> intro h <;> linarith

theorem contrasts (M₂ ξ R₀ R₁ : ℝ) :
    (ξ - 1/6) * (R₁ - R₀) = tail M₂ ξ R₁ - tail M₂ ξ R₀ ∧
    M₂ * (R₁ - R₀) = R₁ * tail M₂ ξ R₀ - R₀ * tail M₂ ξ R₁ := by
  unfold tail
  constructor <;> ring

theorem two_nulls (hne : R₀ ≠ R₁) :
    (tail M₂ ξ R₀ = 0 ∧ tail M₂ ξ R₁ = 0) ↔ M₂ = 0 ∧ ξ = 1/6 := by
  constructor
  · rintro ⟨h₀, h₁⟩
    obtain ⟨hk, hm⟩ := contrasts M₂ ξ R₀ R₁
    rw [h₀, h₁, sub_self] at hk
    rw [h₀, h₁, mul_zero, mul_zero, sub_self] at hm
    exact ⟨(mul_eq_zero.mp hm).resolve_right (sub_ne_zero.mpr hne.symm),
      sub_eq_zero.mp ((mul_eq_zero.mp hk).resolve_right (sub_ne_zero.mpr hne.symm))⟩
  · rintro ⟨rfl, rfl⟩
    simp [tail]

theorem stability (hR : 0 ≤ R₀) (hlt : R₀ < R₁)
    (h₀ : |tail M₂ ξ R₀| ≤ ε₀) (h₁ : |tail M₂ ξ R₁| ≤ ε₁) :
    |ξ - 1/6| ≤ (ε₀ + ε₁) / (R₁ - R₀) ∧
    |M₂| ≤ (R₁ * ε₀ + R₀ * ε₁) / (R₁ - R₀) := by
  have h := sub_pos.mpr hlt
  obtain ⟨hk, hm⟩ := contrasts M₂ ξ R₀ R₁
  constructor
  · apply (le_div_iff₀ h).mpr
    rw [← abs_of_pos h, ← abs_mul, hk, add_comm]
    exact (abs_sub _ _).trans (add_le_add h₁ h₀)
  · apply (le_div_iff₀ h).mpr
    rw [← abs_of_pos h, ← abs_mul, hm]
    have hr := hR.trans hlt.le
    refine (abs_sub _ _).trans ?_
    rw [abs_mul, abs_mul, abs_of_nonneg hr, abs_of_nonneg hR]
    exact add_le_add (mul_le_mul_of_nonneg_left h₀ hr) (mul_le_mul_of_nonneg_left h₁ hR)

/-- The remainder must be relative to the unknown tail, including at zero. -/
theorem finite_bound {d y c e : ℝ} (he : 0 ≤ e) (hc : e < c)
    (error : |y - c*d| ≤ e*|d|) : |d| ≤ |y| / (c-e) := by
  have ht := abs_sub y (y - c*d)
  rw [sub_sub_cancel, abs_mul, abs_of_pos (he.trans_lt hc)] at ht
  apply (le_div_iff₀ (sub_pos.mpr hc)).mpr
  linarith

theorem finite_null {d c e : ℝ} (he : 0 ≤ e) (hc : e < c)
    (error : |0 - c*d| ≤ e*|d|) : d = 0 := by
  have h := finite_bound he hc error
  rw [abs_zero, zero_div] at h
  exact abs_eq_zero.mp (le_antisymm h (abs_nonneg d))

/-- Given the pressure comparison at release, restrict it to the family
with zero tail on unit de Sitter (scalar curvature 12). -/
theorem pressure {m Δp : ℝ} (h : tail M₂ ξ 12 = 0)
    (hp : Δp = -4 * (ξ - 1/6) * m^4) : Δp = (M₂/3) * m^4 := by
  rw [hp, (one_curvature _ _ _).mp h]
  ring

assert_no_sorry one_curvature
assert_no_sorry contrasts
assert_no_sorry two_nulls
assert_no_sorry stability
assert_no_sorry finite_bound
assert_no_sorry finite_null
assert_no_sorry pressure

/-! The gain mixture must give the same field law for every curvature on
the path. This is an exact statement about the whole family. Finite sample
zeros or a uniform error floor do not control derivatives on their own. -/

variable {h : ℝ → ℝ} {b c : ℝ}

/-- The intermediate value argument only requires continuity of the chart. -/
theorem interval_null (path : ∀ t ∈ Set.Icc (0 : ℝ) 1,
    h (R₀ + b*t + c*t^2) = 0) (endpoint : R₁ = R₀ + b + c)
    {x : ℝ} (hx : x ∈ Set.Icc R₀ R₁) : h x = 0 := by
  let R (t : ℝ) := R₀ + b*t + c*t^2
  have hc : Continuous R :=
    (continuous_const.add (continuous_const.mul continuous_id)).add
      (continuous_const.mul (continuous_id.pow 2))
  have hx' : x ∈ Set.Icc (R 0) (R 1) := by simpa [R, endpoint] using hx
  obtain ⟨t, ht, htx⟩ := intermediate_value_Icc zero_le_one hc.continuousOn hx'
  rw [← htx]
  exact path t ht

/-- The ordinary derivative at either endpoint is fixed by its restriction
to the nontrivial closed interval. No continuation beyond it is inferred. -/
theorem interval_slope (path : ∀ t ∈ Set.Icc (0 : ℝ) 1,
    h (R₀ + b*t + c*t^2) = 0) (endpoint : R₁ = R₀ + b + c)
    (span : R₀ < R₁) {x d : ℝ} (hx : x ∈ Set.Icc R₀ R₁)
    (hd : HasDerivAt h d x) : d = 0 := by
  apply (uniqueDiffOn_Icc span x hx).eq_deriv _ hd.hasDerivWithinAt
  exact (hasDerivWithinAt_const x (Set.Icc R₀ R₁) (0 : ℝ)).congr_of_mem
    (fun _ hy => interval_null path endpoint hy) hx

theorem endpoint_slopes (path : ∀ t ∈ Set.Icc (0 : ℝ) 1,
    h (R₀ + b*t + c*t^2) = 0) (endpoint : R₁ = R₀ + b + c)
    (left : 0 < b) (right : 0 < b + 2*c) {d₀ d₁ : ℝ}
    (h₀ : HasDerivAt h d₀ R₀) (h₁ : HasDerivAt h d₁ R₁) :
    d₀ = 0 ∧ d₁ = 0 := by
  have span : R₀ < R₁ := by linarith
  exact ⟨interval_slope path endpoint span ⟨le_rfl, span.le⟩ h₀,
    interval_slope path endpoint span ⟨span.le, le_rfl⟩ h₁⟩

assert_no_sorry interval_null
assert_no_sorry interval_slope
assert_no_sorry endpoint_slopes

end
end ReciprocalSeam.TailCoupling
