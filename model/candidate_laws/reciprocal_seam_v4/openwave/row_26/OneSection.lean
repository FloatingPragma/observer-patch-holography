import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Reconstruction on one spherical section. The optical interpretation
of J and the integrated radial relation mᵢ = rᵢ³(C − Hᵢ) are inputs.
The finite sums below neither infer a physical ruler nor bound quadrature.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/OneSection.lean -/

namespace ReciprocalSeam.OneSection

noncomputable def J (L p K z : ℝ) : ℝ := L + 2*p*z - K*z^2

/-- The line through the two radial samples differs from the quadratic
by K times 1 − z². The nonradial sample can be oblique. -/
theorem extract {L p K z plus minus other : ℝ} (hz : z^2 ≠ 1)
    (outward : plus = J L p K 1) (inward : minus = J L p K (-1))
    (third : other = J L p K z) :
    p = (plus-minus)/4 ∧
    K = (other - ((1+z)*plus+(1-z)*minus)/2)/(1-z^2) ∧
    L = (plus+minus)/2 + K := by
  rw [outward, inward, third]
  unfold J
  refine ⟨by ring, ?_, by ring⟩
  apply (eq_div_iff (sub_ne_zero.mpr (Ne.symm hz))).mpr
  ring

theorem tangent {L p K b n D m r : ℝ}
    (component : L = -b + n) (time : b = -D/r^3) (angular : n = 2*m/r^3) :
    J L p K 0 = L ∧ L = (D + 2*m)/r^3 := by
  constructor
  · simp [J]
  · rw [component, time, angular, add_div, neg_div, neg_neg]

variable {ι : Type*} {s : Finset ι} {w r m H L D : ι → ℝ}

noncomputable def mean (s : Finset ι) (w f : ι → ℝ) : ℝ :=
  (∑ i ∈ s, w i * f i) / (∑ i ∈ s, w i)

/-- H is the supplied radial primitive, with a common lower endpoint.
One shell fixes its single integration constant. A nonzero normalized
third moment also rules out zero total weight. -/
theorem anchor {C M : ℝ} (moment : mean s w (fun i => r i ^ 3) ≠ 0)
    (mass : ∀ i ∈ s, m i = r i ^ 3 * (C-H i)) (shell : mean s w m = M) :
    C = (M + mean s w (fun i => r i ^ 3 * H i)) / mean s w (fun i => r i ^ 3) := by
  have h : C * (∑ i ∈ s, w i * r i ^ 3) =
      (∑ i ∈ s, w i * m i) + ∑ i ∈ s, w i * (r i ^ 3 * H i) := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl ?_
    intro i hi
    rw [mass i hi]
    ring
  apply (eq_div_iff moment).mpr
  rw [← shell]
  unfold mean
  simp only [div_eq_mul_inv]
  linear_combination (∑ i ∈ s, w i)⁻¹ * h

theorem unique {C C' : ℝ} {m' : ι → ℝ}
    (moment : mean s w (fun i => r i ^ 3) ≠ 0)
    (first : ∀ i ∈ s, m i = r i ^ 3 * (C-H i))
    (second : ∀ i ∈ s, m' i = r i ^ 3 * (C'-H i))
    (same : mean s w m = mean s w m') : C = C' := by
  exact (anchor moment first same).trans (anchor moment second rfl).symm

/-- Recover D at any positive radius with the same integration constant. -/
theorem release {R c h massValue forceValue lengthValue : ℝ} (radius : 0 < R)
    (mass : massValue = R^3*(c-h))
    (length : lengthValue = (forceValue + 2*massValue)/R^3) :
    forceValue = R^3 * (lengthValue - 2*(c-h)) := by
  have hL := (eq_div_iff (pow_ne_zero 3 radius.ne')).mp length
  rw [mass] at hL
  linear_combination -hL

/-- A tangential profile alone suffices for a mean once the mean of m
is known. K and its primitive are unnecessary for this comparison. -/
theorem mean_release {p K : ι → ℝ} (_total : (∑ i ∈ s, w i) ≠ 0)
    (length : ∀ i ∈ s, r i ^ 3 * L i = D i + 2*m i) :
    mean s w D = mean s w (fun i => r i ^ 3 * J (L i) (p i) (K i) 0)
      - 2 * mean s w m := by
  have h : (∑ i ∈ s, w i * D i) =
      (∑ i ∈ s, w i * (r i ^ 3 * L i)) - 2*(∑ i ∈ s, w i * m i) := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl ?_
    intro i hi
    rw [length i hi]
    ring
  have jt (i : ι) : J (L i) (p i) (K i) 0 = L i := by simp [J]
  simp only [mean, jt, h, div_eq_mul_inv]
  ring

assert_no_sorry extract
assert_no_sorry tangent
assert_no_sorry anchor
assert_no_sorry unique
assert_no_sorry release
assert_no_sorry mean_release

end ReciprocalSeam.OneSection
