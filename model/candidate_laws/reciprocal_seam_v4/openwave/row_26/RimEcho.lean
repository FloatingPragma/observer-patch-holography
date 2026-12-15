import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.TangentCone.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! Two weighted means of local echo coefficients on a static spherical collar.
The echo jet, common physical identification and the two small-ball signs are
hypotheses. The exact sign argument concerns the interior of the collar.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/RimEcho.lean -/

namespace ReciprocalSeam.RimEcho
open Set

/-- Algebra after differentiating the return coefficients at fixed areal radius. -/
theorem invert (r h p j dp m d : ℝ) (hr : 0 < r) (hh : 0 < h)
    (four : 2*h*d + 2*(2*h-1)*m = -r*h^2*p)
    (six : 2*h^3*j = (6+7*r^2)*h^2*p - 3*r*h^3*dp + 6*r*m) :
    m = h^3*j/(3*r) - h^2*(6+7*r^2)*p/(6*r) + h^3*dp/2 ∧
    d = -r*h*p/2 - (2-1/h)*m := by
  constructor
  · field_simp
    linarith only [six]
  · field_simp
    linear_combination four

/-- The derivative of the adjustment function in the normalized radial variable. -/
theorem weights (x w l r a b : ℝ) (width : 0 < l)
    (scale : w*l = 6*x*(1-x)) (tilt : 100*r*a = 9*l*x*(1-x))
    (adjustment : b = 3*x^2*(1-x)^2) :
    b = (50/9)*r*w*a ∧ 6*x*(1-x)*(1-2*x)/l = (1-2*x)*w := by
  constructor
  · rw [adjustment]
    linear_combination -(w/18) * tilt - x*(1-x)/2 * scale
  · field_simp
    linear_combination -(1-2*x) * scale

variable {u v : ℝ} {m dm d w a x b A B : ℝ → ℝ}

/-- A source below the first mean and above the second forces the two
physical responses. A and B accumulate the means from the same lower rim.
The calibration premise says the normalized first mean reads a constant
correctly. No calibration uses the value of the pulse. -/
theorem recover (T : ℝ) (order : u < v)
    (radius : 0 < u)
    (md : ∀ r ∈ Icc u v, HasDerivAt m (dm r) r)
    (first : ∀ r ∈ Icc u v, HasDerivAt A (2*(1-x r)*w r*m r) r)
    (second : ∀ r ∈ Icc u v, HasDerivAt B (w r*(m r+a r*(d r-m r))) r)
    (bd : ∀ r ∈ Icc u v, HasDerivAt b ((1-2*x r)*w r) r)
    (edge : b u = 0 ∧ b v = 0)
    (factor : ∀ r ∈ Ioo u v, b r = (50/9)*r*w r*a r)
    (pos : ∀ r ∈ Ioo u v, 0 < w r*a r)
    (sign : ∀ r ∈ Ioo u v, 0 ≤ dm r ∧ 0 ≤ 25*r*dm r + 9*(d r-m r))
    (cal : ∀ c, (∀ r ∈ Icc u v, m r = c) → A v - A u = c)
    (left : T ≤ A v - A u) (right : B v - B u ≤ T) :
    (∀ r ∈ Icc u v, m r = T) ∧ (∀ r ∈ Ioo u v, d r = T) := by
  let F := fun r => B r - A r + b r*m r
  have rate : ∀ r ∈ Ioo u v, HasDerivAt F
      (w r*a r*(d r-m r+(50/9)*r*dm r)) r := by
    intro r hr
    have hc := Ioo_subset_Icc_self hr
    have h := ((second r hc).sub (first r hc)).add ((bd r hc).mul (md r hc))
    convert h using 1
    rw [factor r hr]
    ring
  have cont : ContinuousOn F (Icc u v) := by
    exact ((HasDerivAt.continuousOn second).sub (HasDerivAt.continuousOn first)).add
      ((HasDerivAt.continuousOn bd).mul (HasDerivAt.continuousOn md))
  have good : ∀ r ∈ Ioo u v, 0 ≤ r*dm r := fun r hr =>
    mul_nonneg (radius.trans hr.1).le (sign r hr).1
  have mono : MonotoneOn F (Icc u v) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc u v) cont
      (f' := fun r => w r*a r*(d r-m r+(50/9)*r*dm r))
    · rw [interior_Icc]
      exact fun r hr => (rate r hr).hasDerivWithinAt
    · rw [interior_Icc]
      intro r hr
      exact mul_nonneg (pos r hr).le (by linarith only [(sign r hr).2, good r hr])
  have endcmp : F v ≤ F u := by
    dsimp [F]
    rw [edge.1, edge.2]
    linarith
  have eq : ∀ r ∈ Icc u v, F r = F u := fun r hr =>
    le_antisymm ((mono hr (right_mem_Icc.mpr order.le) hr.2).trans endcmp)
      (mono (left_mem_Icc.mpr order.le) hr hr.1)
  have zero : ∀ r ∈ Ioo u v, dm r = 0 ∧ d r = m r := by
    intro r hr
    have hz : HasDerivWithinAt F 0 (Icc u v) r :=
      (hasDerivWithinAt_const r (Icc u v) (F u)).congr_of_mem eq (Ioo_subset_Icc_self hr)
    have h := UniqueDiffWithinAt.eq_deriv _ (uniqueDiffOn_Icc order r (Ioo_subset_Icc_self hr))
      (rate r hr).hasDerivWithinAt hz
    have z := (mul_eq_zero.mp h).resolve_left (pos r hr).ne'
    have zs : r*dm r = 0 := by linarith only [z, good r hr, (sign r hr).2]
    exact ⟨(mul_eq_zero.mp zs).resolve_left (radius.trans hr.1).ne', by linarith only [z,zs]⟩
  have up : MonotoneOn m (Icc u v) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc u v)
      (HasDerivAt.continuousOn md) (f' := dm)
    · exact fun r hr => (md r (interior_subset hr)).hasDerivWithinAt
    · rw [interior_Icc]; exact fun r hr => (sign r hr).1
  have down : MonotoneOn (fun r => -m r) (Icc u v) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc u v)
      (HasDerivAt.continuousOn md).neg (f' := fun r => -dm r)
    · exact fun r hr => (md r (interior_subset hr)).neg.hasDerivWithinAt
    · rw [interior_Icc]
      intro r hr
      simp only [(zero r hr).1, neg_zero, le_refl]
  have same : ∀ r ∈ Icc u v, m r = m u := fun r hr =>
    le_antisymm (neg_le_neg_iff.mp (down (left_mem_Icc.mpr order.le) hr hr.1))
      (up (left_mem_Icc.mpr order.le) hr hr.1)
  have ends := (eq v (right_mem_Icc.mpr order.le))
  dsimp [F] at ends
  rw [edge.1,edge.2] at ends
  have val : m u = T := by linarith only [ends, left, right, cal (m u) same]
  exact ⟨fun r hr => (same r hr).trans val,
    fun r hr => (zero r hr).2.trans ((same r (Ioo_subset_Icc_self hr)).trans val)⟩

assert_no_sorry invert
assert_no_sorry weights
assert_no_sorry recover

end ReciprocalSeam.RimEcho
