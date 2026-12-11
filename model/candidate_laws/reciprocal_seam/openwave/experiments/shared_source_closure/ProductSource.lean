import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog

/-! First variations on the positive support of a finite record distribution.
The tangent of the joint record may correlate the panels arbitrarily. -/

namespace ProductSource

open Finset

variable {I J : Type*} [Fintype I] [Fintype J]

noncomputable def response (p d : I → ℝ) : ℝ := ∑ i, -(d i * Real.log (p i))

/-- The modular expectation is the Shannon first variation for a normalized
path. Zero-probability cells are omitted from the fixed positive support. -/
theorem entropy_derivative (p d : I → ℝ) (hp : ∀ i, 0 < p i)
    (hd : ∑ i, d i = 0) :
    HasDerivAt (fun t : ℝ => ∑ i, Real.negMulLog (p i + t*d i)) (response p d) 0 := by
  have h (i : I) : HasDerivAt (fun t : ℝ => Real.negMulLog (p i + t*d i))
      ((-Real.log (p i) - 1) * d i) 0 := by
    have lin : HasDerivAt (fun t : ℝ => p i + t*d i) (d i) 0 := by
      simpa using ((hasDerivAt_id (0 : ℝ)).mul_const (d i)).const_add (p i)
    have outer : HasDerivAt Real.negMulLog (-Real.log (p i) - 1) (p i + 0*d i) := by
      simpa using Real.hasDerivAt_negMulLog (hp i).ne'
    exact outer.comp 0 lin
  have eq : (∑ i, (-Real.log (p i) - 1) * d i) = response p d := by
    simp only [sub_mul, one_mul, sum_sub_distrib, hd, sub_zero, response]
    exact sum_congr rfl (fun i _ => by ring)
  rw [← eq]
  exact HasDerivAt.fun_sum (fun i _ => h i)

/-- At independent reference the entire response is fixed by the two
marginal variations, even for a non-product joint preparation path. -/
theorem independent_reference (p : I → ℝ) (q : J → ℝ)
    (hp : ∀ i, 0 < p i) (hq : ∀ j, 0 < q j) (d : I → J → ℝ) :
    (∑ i, ∑ j, -(d i j * Real.log (p i * q j))) =
      response p (fun i => ∑ j, d i j) + response q (fun j => ∑ i, d i j) := by
  have cell (i : I) (j : J) :
      -(d i j * Real.log (p i * q j)) =
        -(d i j * Real.log (p i)) + -(d i j * Real.log (q j)) := by
    rw [Real.log_mul (hp i).ne' (hq j).ne']
    ring
  simp_rw [cell, sum_add_distrib]
  unfold response
  congr 1
  · simp only [sum_mul, sum_neg_distrib]
  · rw [sum_comm]
    simp only [sum_mul, sum_neg_distrib]

/-- If both marginal first variations are j and the joint first variation
is √2 j, the necessary first variation of mutual information is fixed. -/
theorem required_mutual_information (j joint : ℝ) (h : joint = Real.sqrt 2 * j) :
    j + j - joint = (2 - Real.sqrt 2) * j := by rw [h]; ring

end ProductSource

namespace TripodRanges

/-- Three squared transverse distances plus the squared vector sum equal
three times the sum of the squared radial lengths, in any Euclidean dimension. -/
theorem ranges {I : Type*} [Fintype I] (a b c : I → ℝ) :
    (∑ i, (a i-b i)^2) + (∑ i, (b i-c i)^2) + (∑ i, (c i-a i)^2) +
      (∑ i, (a i+b i+c i)^2) =
      3 * ((∑ i, (a i)^2) + (∑ i, (b i)^2) + (∑ i, (c i)^2)) := by
  simp only [← Finset.sum_add_distrib, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- The native tripod's reported leg and side lengths are 1 and 2. A
common absolute tolerance must satisfy this bound on a Euclidean reading. -/
theorem tripod_tolerance {I : Type*} [Fintype I] (a b c : I → ℝ) (e : ℝ)
    (ha : (∑ i, (a i)^2) ≤ (1+e)^2)
    (hb : (∑ i, (b i)^2) ≤ (1+e)^2)
    (hc : (∑ i, (c i)^2) ≤ (1+e)^2)
    (hab : (2-e)^2 ≤ ∑ i, (a i-b i)^2)
    (hbc : (2-e)^2 ≤ ∑ i, (b i-c i)^2)
    (hca : (2-e)^2 ≤ ∑ i, (c i-a i)^2) :
    (2-e)^2 ≤ 3*(1+e)^2 := by
  have hz : 0 ≤ ∑ i, (a i+b i+c i)^2 := Finset.sum_nonneg (fun i _ => sq_nonneg _)
  linarith [ranges a b c]

end TripodRanges
