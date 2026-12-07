import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

namespace OPH.Observers.TwoClockRadar

/-- For positive radii and an unknown bearing, aligning both reflection sites
maximises the de Sitter embedding inner product. Here c1,c2 are the positive
hyperbolic cosines and s1,s2 the nonnegative hyperbolic sines of their radii. -/
theorem aligned_bounds_angle (t c1 c2 s1 s2 a : ℝ) (hc1 : 0 < c1)
    (hc2 : 0 < c2) (hs1 : 0 ≤ s1) (hs2 : 0 ≤ s2) (ha : a ≤ 1) :
    (t+s1*s2*a)/(c1*c2) ≤ (t+s1*s2)/(c1*c2) := by
  apply div_le_div_of_nonneg_right _ (mul_nonneg hc1.le hc2.le)
  have h : s1*s2*a ≤ s1*s2 := by
    simpa using mul_le_mul_of_nonneg_left ha (mul_nonneg hs1 hs2)
  linarith

/-- The upper comparison only uses the clock's recorded elapsed and the
monotone distance envelope. It does not assume a geodesic for that clock. -/
theorem exclude_tail {d : ℝ → ℝ} {h₀ h measured : ℝ}
    (decreases : Antitone d) (excluded : d h₀ < measured) (later : h₀ ≤ h) :
    ¬ measured ≤ d h := not_le.mpr (lt_of_le_of_lt (decreases later) excluded)

/-- Strict decrease makes a calibrated, saturating radial-clock readout
injective for H, without a second orbit or fixed initial radial velocity. -/
theorem free_rate_unique {d : ℝ → ℝ} (strict : StrictAnti d)
    {h k : ℝ} (matched : d h = d k) : h = k := strict.injective matched

/-- If two permitted curvature values fit exactly the same raw record boxes,
those records do not logically force their value to coincide. -/
theorem compatible_pair {fits : ℝ → Prop} {h k : ℝ} (hh : fits h)
    (hk : fits k) (apart : h ≠ k) : ¬ ∃ x, ∀ y, fits y → y=x := by
  rintro ⟨x, only⟩
  exact apart ((only h hh).trans (only k hk).symm)

end OPH.Observers.TwoClockRadar
