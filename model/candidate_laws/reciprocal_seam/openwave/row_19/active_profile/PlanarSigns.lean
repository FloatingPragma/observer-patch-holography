import Mathlib.Analysis.Complex.MeanValue
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A comparison of the same unresolved signs at two sites. The circle kernel
uses complex coordinates x - i y. The plane density and any conversion from
a work response to motion are external to these identities.
-/

set_option autoImplicit false

namespace PlanarSigns

open Finset Metric Real

/-- Orthogonal sign records eliminate the mixed terms of a linear response.
Apply one component at a time. No Gaussian law is needed. -/
theorem common_record {I K : Type*} [Fintype I] [Fintype K] [DecidableEq I]
    (p : K → ℝ) (σ : K → I → ℝ) (a b : I → ℝ)
    (orthogonal : ∀ i j, ∑ k, p k * σ k i * σ k j = if i = j then 1 else 0) :
    ∑ k, p k * (∑ i, σ k i * a i) * (∑ j, σ k j * b j) = ∑ i, a i * b i := by
  have inner (k : K) :
      p k * (∑ i, σ k i * a i) * (∑ j, σ k j * b j) =
        ∑ i, ∑ j, p k * σ k i * σ k j * (a i * b j) := by
    rw [mul_sum _ _ (p k), sum_mul]
    refine sum_congr rfl (fun i _ => ?_)
    rw [mul_sum]
    exact sum_congr rfl (fun j _ => by ring)
  simp_rw [inner]
  rw [sum_comm]
  refine sum_congr rfl (fun i _ => ?_)
  rw [sum_comm]
  simp [← sum_mul, orthogonal]

/-- A source beyond the test circle gives its original home vector. -/
theorem beyond_circle (y : ℂ) (r : ℝ) (hr : 0 < r) (hy : r < ‖y‖) :
    circleAverage (fun z => (z - y)⁻¹) 0 r = (-y)⁻¹ := by
  have d : DifferentiableOn ℂ (fun z => (z - y)⁻¹) (closedBall 0 |r|) := by
    apply (differentiableOn_id.sub_const y).inv
    intro z hz
    apply sub_ne_zero.mpr
    intro h
    change z = y at h
    rw [h, mem_closedBall, dist_zero_right, abs_of_pos hr] at hz
    exact hy.not_ge hz
  simpa using (d.mono closure_ball_subset_closedBall).diffContOnCl.circleAverage

/-- A noncentral source inside the test circle gives zero angular mean. -/
theorem within_circle (y : ℂ) (r : ℝ) (hy : y ≠ 0) (h : ‖y‖ < r) :
    circleAverage (fun z => (z - y)⁻¹) 0 r = 0 := by
  have hr : 0 < r := lt_of_le_of_lt (norm_nonneg y) h
  have mem : y ∈ ball (0 : ℂ) |r| := by
    rwa [mem_ball, dist_zero_right, abs_of_pos hr]
  have neq (z : ℂ) (hz : z ∈ sphere (0 : ℂ) |r|) : z - y ≠ 0 := by
    apply sub_ne_zero.mpr
    intro he
    rw [he, mem_sphere, dist_zero_right, abs_of_pos hr] at hz
    exact h.ne hz
  have good : CircleIntegrable (fun z => ((z-0)/(z-y)) • y⁻¹) 0 r := by
    apply ContinuousOn.circleIntegrable'
    exact ((continuousOn_id.sub continuousOn_const).div
      (continuousOn_id.sub continuousOn_const) neq).smul continuousOn_const
  calc
    _ = circleAverage (fun z => ((z-0)/(z-y)) • y⁻¹ - y⁻¹) 0 r := by
      apply circleAverage_congr_sphere
      intro z hz
      have hz' := neq z hz
      simp only [smul_eq_mul, sub_zero]
      field_simp
      ring
    _ = 0 := by
      rw [circleAverage_fun_sub good (circleIntegrable_const _ _ _),
        DiffContOnCl.circleAverage_smul_div diffContOnCl_const mem,
        circleAverage_const, sub_self]

/-- Under a uniform planar density, one shell count contributes one inverse
power of radius after the two field factors. Each full doubling gives the
same work contrast, irrespective of its starting radius. -/
theorem octave (c r : ℝ) (hr : 0 < r) :
    (∫ d in r..2*r, c * d⁻¹) = c * Real.log 2 := by
  rw [intervalIntegral.integral_const_mul, integral_inv_of_pos hr (by positivity),
    mul_div_cancel_right₀ _ hr.ne']

/-- Interior derivative for a fixed outer cutoff. The potential is minus
this work. This does not give a transport or inertial law. -/
theorem radial_derivative (c L r : ℝ) (hr : 0 < r) :
    HasDerivAt (fun x => c * (Real.log L - Real.log x)) (-(c / r)) r := by
  simpa [div_eq_mul_inv] using
    ((Real.hasDerivAt_log hr.ne').const_sub (Real.log L)).const_mul c

assert_no_sorry common_record
assert_no_sorry beyond_circle
assert_no_sorry within_circle
assert_no_sorry octave
assert_no_sorry radial_derivative
#print axioms common_record
#print axioms beyond_circle
#print axioms within_circle
#print axioms octave
#print axioms radial_derivative

end PlanarSigns
