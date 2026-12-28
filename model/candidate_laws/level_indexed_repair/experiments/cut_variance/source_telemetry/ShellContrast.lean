import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.ShellContrast

/-- At a matched outer probe, a common nonzero coupling and identical
background suffice for an equal-reading mass comparison. -/
theorem outer_motion_matches_mass (background coupling first second : ℝ)
    (h : coupling ≠ 0) (same : background + coupling * first = background + coupling * second) :
    first = second :=
  mul_left_cancel₀ h (add_left_cancel same)

/-- t is the squared aperture radius, z the inverse squared shell radius. -/
noncomputable def shell (t z : ℝ) := (Real.sqrt (1 - t*z) + (Real.sqrt (1 - t*z))⁻¹ - 2) / 2

noncomputable def rate (t z : ℝ) := t^2*z / (4 * (Real.sqrt (1 - t*z))^3)

theorem shell_derivative (t z : ℝ) (hz : 0 < 1 - t*z) :
    HasDerivAt (shell t) (rate t z) z := by
  let c := Real.sqrt (1 - t*z)
  have hc : 0 < c := Real.sqrt_pos.2 hz
  have hsq : c^2 = 1 - t*z := Real.sq_sqrt hz.le
  have h : HasDerivAt (fun w : ℝ => 1 - t*w) (-t) z := by
    simpa using ((hasDerivAt_id z).const_mul t).const_sub 1
  have d := h.sqrt (ne_of_gt hz)
  have di := d.inv (ne_of_gt hc)
  have total := (((d.add di).sub_const 2).div_const 2)
  change HasDerivAt (shell t) _ z at total
  convert total using 1
  change t^2*z / (4*c^3) = (-t/(2*c) + -(-t/(2*c))/c^2)/2
  field_simp [ne_of_gt hc]
  nlinarith only [congrArg (fun a : ℝ => t * a) hsq]

/-- The squared ratio of the two square-root factors grows towards the lens. -/
theorem ratio_increases {A B x y : ℝ} (h : A < B) (hxy : x < y)
    (hx : 0 < 1-B*x) (hy : 0 < 1-B*y) :
    (1-A*x)/(1-B*x) < (1-A*y)/(1-B*y) := by
  apply (div_lt_div_iff₀ hx hy).2
  nlinarith [mul_pos (sub_pos.mpr h) (sub_pos.mpr hxy)]

/-- On an interval the observed two-channel slope equals a local rate ratio. -/
theorem slope_witness {a b : ℝ} (hab : a < b) (f g df dg : ℝ → ℝ)
    (hf : ContinuousOn f (Set.Icc a b)) (hg : ContinuousOn g (Set.Icc a b))
    (hdf : ∀ z ∈ Set.Ioo a b, HasDerivAt f (df z) z)
    (hdg : ∀ z ∈ Set.Ioo a b, HasDerivAt g (dg z) z)
    (hn : g b ≠ g a) (hp : ∀ z ∈ Set.Ioo a b, 0 < dg z) :
    ∃ z ∈ Set.Ioo a b, (f b - f a)/(g b - g a) = df z / dg z := by
  obtain ⟨z, hz, e⟩ := exists_ratio_hasDerivAt_eq_ratio_slope f df hab hf hdf g dg hg hdg
  exact ⟨z, hz, (div_eq_div_iff (sub_ne_zero.mpr hn) (ne_of_gt (hp z hz))).2
    (by linarith only [e])⟩

/-- Determinant of the diagonal-minus-off-diagonal covariance from two switches. -/
theorem covariance_det (p q r s : ℝ) :
    (p*r)*(q*s) - ((p*s+q*r)/2)^2 = -(p*s-q*r)^2/4 := by ring

end OPH.ShellContrast
