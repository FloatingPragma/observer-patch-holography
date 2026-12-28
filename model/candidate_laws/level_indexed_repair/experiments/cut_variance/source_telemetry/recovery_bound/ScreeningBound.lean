import Mathlib.Analysis.Convex.Jensen
import Mathlib.Analysis.SpecialFunctions.BinaryEntropy

namespace OPH.PaidRecovery

open scoped BigOperators

/-- For fixed records and a fixed-support exposure, the slope of conditional
entropy is the sum of each exposure derivative times its posterior log loss.
A rate budget bounds this sum on every finite set of preparations. -/
theorem score_bound {ι : Type*} (s : Finset ι) (p dp loss : ι → ℝ) (L : ℝ)
    (hrate : ∀ i ∈ s, |dp i| ≤ L * p i) (hloss : ∀ i ∈ s, 0 ≤ loss i) :
    |∑ i ∈ s, dp i * loss i| ≤ L * ∑ i ∈ s, p i * loss i := by
  calc
    _ ≤ ∑ i ∈ s, |dp i * loss i| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ i ∈ s, L * (p i * loss i) := Finset.sum_le_sum fun i hi => by
      rw [abs_mul, abs_of_nonneg (hloss i hi), ← mul_assoc]
      exact mul_le_mul_of_nonneg_right (hrate i hi) (hloss i hi)
    _ = _ := (Finset.mul_sum ..).symm

/-- For binary targets, e r is the minority posterior in reading class r.
Its entropy is binEntropy (e r) by symmetry. The optimal average error
is the class-weighted minority probability. -/
theorem conditional_binary_bound {ι : Type*} (s : Finset ι) (w e : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hs : ∑ i ∈ s, w i = 1)
    (he : ∀ i ∈ s, e i ∈ Set.Icc (0 : ℝ) 1) :
    ∑ i ∈ s, w i * Real.binEntropy (e i) ≤
      Real.binEntropy (∑ i ∈ s, w i * e i) := by
  simpa only [smul_eq_mul] using Real.strictConcave_binEntropy.concaveOn.le_map_sum hw hs he

end OPH.PaidRecovery
