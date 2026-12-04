import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic

namespace OPH.ReciprocalSeam.WeightedWaist

/-- A nonnegative mark-dependent area sum at three equally spaced windows.
A permanent home area is another bin with equal counts in all three windows.
The bin coefficients can be bounded from below by exact integer square roots. -/
theorem weighted_waist_convex
    {ι : Type*} (s : Finset ι) (w a b c : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i) (hc : ∀ i, 0 ≤ c i)
    (cert : 0 < ∑ i ∈ s, w i * (a i + c i + 2 * √(a i * c i) - 4 * b i)) :
    2 * √(∑ i ∈ s, w i * b i) < √(∑ i ∈ s, w i * a i) + √(∑ i ∈ s, w i * c i) := by
  have cs := Real.sum_sqrt_mul_sqrt_le s (f := fun i ↦ w i * a i) (g := fun i ↦ w i * c i)
    (fun i ↦ mul_nonneg (hw i) (ha i)) (fun i ↦ mul_nonneg (hw i) (hc i))
  have hsum : (∑ i ∈ s, √(w i * a i) * √(w i * c i)) =
      ∑ i ∈ s, w i * √(a i * c i) := by
    apply Finset.sum_congr rfl
    intro i _
    rw [Real.sqrt_mul (hw i), Real.sqrt_mul (hw i), Real.sqrt_mul (ha i)]
    calc
      √(w i) * √(a i) * (√(w i) * √(c i)) =
          (√(w i)) ^ 2 * (√(a i) * √(c i)) := by ring
      _ = _ := by rw [Real.sq_sqrt (hw i)]
  dsimp only at cs
  rw [hsum] at cs
  have hd : (∑ i ∈ s, w i * (a i + c i + 2 * √(a i * c i) - 4 * b i)) =
      ∑ i ∈ s, (w i * a i + w i * c i + 2 * (w i * √(a i * c i)) - 4 * (w i * b i)) := by
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [hd] at cert
  simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum] at cert
  have hA := Finset.sum_nonneg (s := s) (fun i _ ↦ mul_nonneg (hw i) (ha i))
  have hB := Finset.sum_nonneg (s := s) (fun i _ ↦ mul_nonneg (hw i) (hb i))
  have hC := Finset.sum_nonneg (s := s) (fun i _ ↦ mul_nonneg (hw i) (hc i))
  by_contra! he
  have hsquare := mul_self_le_mul_self (show 0 ≤ √(∑ i ∈ s, w i * a i) + √(∑ i ∈ s, w i * c i)
      by positivity) he
  nlinarith [Real.sq_sqrt hA, Real.sq_sqrt hB, Real.sq_sqrt hC]

end OPH.ReciprocalSeam.WeightedWaist
