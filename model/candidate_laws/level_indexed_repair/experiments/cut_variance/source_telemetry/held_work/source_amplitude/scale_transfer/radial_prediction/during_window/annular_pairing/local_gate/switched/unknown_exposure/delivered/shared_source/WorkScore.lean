import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic

namespace OPH.PaidSource

open Finset
variable {I : Type*} [Fintype I]

noncomputable def entropy (p : I → ℝ) : ℝ := -∑ i, p i * Real.log (p i)
noncomputable def relative (q p : I → ℝ) : ℝ := ∑ i, q i * Real.log (q i / p i)
def mean (p w : I → ℝ) : ℝ := ∑ i, p i * w i

/-- If the independently measured task is affine in the reference log odds,
    the entire finite-displacement error is the relative entropy. -/
theorem balance (p q w : I → ℝ) (a b : ℝ) (hp : ∀ i, p i ≠ 0)
    (pn : ∑ i, p i = 1) (qn : ∑ i, q i = 1)
    (score : ∀ i, -Real.log (p i) = a + b * w i) :
    entropy q - entropy p = b * (mean q w - mean p w) - relative q p := by
  have relative_split : relative q p =
      ∑ i, q i * Real.log (q i) - ∑ i, q i * Real.log (p i) := by
    unfold relative
    rw [← sum_sub_distrib]
    apply sum_congr rfl
    intro i _
    by_cases z : q i = 0
    · simp [z]
    · rw [Real.log_div z (hp i)]
      ring
  have cross (r : I → ℝ) (rn : ∑ i, r i = 1) :
      ∑ i, r i * Real.log (p i) = -(a + b * mean r w) := by
    unfold mean
    calc
      _ = ∑ i, ((-a) * r i + (-b) * (r i * w i)) := by
        apply sum_congr rfl
        intro i _
        have eq : Real.log (p i) = -(a + b * w i) := by linarith [score i]
        rw [eq]
        ring
      _ = _ := by rw [sum_add_distrib, ← mul_sum, ← mul_sum, rn]; ring
  unfold entropy
  rw [relative_split, cross q qn, cross p pn]
  ring

/-- A componentwise quadratic allowance for positive reference and perturbed
    frequencies. Together with the finite balance it certifies the first law
    for every two-sided infinitesimal change at an interior reference. -/
theorem relative_bounds (p q : I → ℝ) (pp : ∀ i, 0 < p i) (qp : ∀ i, 0 < q i)
    (pn : ∑ i, p i = 1) (qn : ∑ i, q i = 1) :
    0 ≤ relative q p ∧ relative q p ≤ ∑ i, (q i - p i)^2 / p i := by
  have zero : ∑ i, (q i - p i) = 0 := by rw [sum_sub_distrib, pn, qn, sub_self]
  have lower (i : I) : q i - p i ≤ q i * Real.log (q i / p i) := by
    have v := Real.log_le_sub_one_of_pos (div_pos (pp i) (qp i))
    rw [Real.log_div (pp i).ne' (qp i).ne'] at v
    have m := mul_le_mul_of_nonneg_left v (qp i).le
    have rhs : q i * (p i / q i - 1) = p i - q i := by field_simp [(qp i).ne']
    rw [rhs] at m
    rw [Real.log_div (qp i).ne' (pp i).ne']
    linarith [show q i * (Real.log (q i) - Real.log (p i)) = -(q i * (Real.log (p i) - Real.log (q i))) by ring]
  have upper (i : I) : q i * Real.log (q i / p i) ≤
      (q i - p i)^2 / p i + (q i - p i) := by
    calc
      _ ≤ q i * (q i / p i - 1) := mul_le_mul_of_nonneg_left
        (Real.log_le_sub_one_of_pos (div_pos (qp i) (pp i))) (qp i).le
      _ = _ := by field_simp [(pp i).ne']; ring
  constructor
  · rw [← zero]
    exact sum_le_sum fun i _ => lower i
  · have h := Finset.sum_le_sum (s := univ) (fun i _ => upper i)
    rw [sum_add_distrib, zero, add_zero] at h
    exact h

end OPH.PaidSource
