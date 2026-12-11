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

namespace ExteriorCapacity

open scoped BigOperators

/-- The ordinary probability of an interior history is its number of exterior
completions divided by their total. Every normalized first variation of its
entropy plus mean log completion count then vanishes. -/
theorem stationary {I : Type*} [Fintype I] (v d : I → ℝ) (Z : ℝ)
    (hd : ∀ i, 0 < d i) (hZ : 0 < Z) (hv : ∑ i, v i = 0) :
    ∑ i, v i * (-Real.log (d i / Z) + Real.log (d i)) = 0 := by
  simp_rw [fun i => Real.log_div (hd i).ne' hZ.ne']
  simp [← Finset.sum_mul, hv]

/-- Finite displacements lose precisely the relative entropy of the new
interior readings with respect to the measured ordinary distribution. -/
theorem displacement {I : Type*} [Fintype I] (p d : I → ℝ) (Z : ℝ)
    (hd : ∀ i, 0 < d i) (hZ : 0 < Z) (hm : ∑ i, p i = 1) :
    ∑ i, (-p i * Real.log (p i) + p i * Real.log (d i) +
      p i * Real.log (p i / (d i / Z))) = Real.log Z := by
  calc
    _ = ∑ i, p i * Real.log Z := by
      apply Finset.sum_congr rfl
      intro i _
      by_cases hp : p i = 0
      · simp [hp]
      · rw [Real.log_div hp (div_pos (hd i) hZ).ne', Real.log_div (hd i).ne' hZ.ne']
        ring
    _ = _ := by rw [← Finset.sum_mul, hm, one_mul]

/-- Gibbs' inequality includes histories with zero weight in the changed
preparation. Thus the ordinary reading attains the finite maximum. -/
theorem divergence_nonneg {I : Type*} [Fintype I] (p q : I → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i)
    (hpm : ∑ i, p i = 1) (hqm : ∑ i, q i = 1) :
    0 ≤ ∑ i, p i * Real.log (p i / q i) := by
  have term (i : I) : p i - q i ≤ p i * Real.log (p i / q i) := by
    rcases eq_or_lt_of_le (hp i) with hz | hpos
    · rw [← hz]
      simpa using (hq i).le
    · calc
        p i - q i = p i * (1 - (p i / q i)⁻¹) := by
          field_simp
        _ ≤ _ := mul_le_mul_of_nonneg_left
          (Real.one_sub_inv_le_log_of_pos (div_pos hpos (hq i))) (hp i)
  have bound := Finset.sum_le_sum (s := Finset.univ) (fun i _ => term i)
  simpa [Finset.sum_sub_distrib, hpm, hqm] using bound

end ExteriorCapacity
