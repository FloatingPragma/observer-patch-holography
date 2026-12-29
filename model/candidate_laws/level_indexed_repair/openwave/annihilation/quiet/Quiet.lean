import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.QuietMultiplicity

open scoped BigOperators

/-- Use the two detection settings on the same weighted preparations. -/
theorem quiet_variance {ι : Type*} (s : Finset ι) (w x : ι → ℝ) (a : ℝ)
    (norm : ∑ i ∈ s, w i = 1) :
    ∑ i ∈ s, w i * (x i - a)^2 =
      (∑ i ∈ s, w i * (x i)^2) - 2*a*(∑ i ∈ s, w i*x i) + a^2 := by
  calc
    _ = ∑ i ∈ s, (w i * (x i)^2 - 2*a*(w i*x i) + a^2*w i) := by
      apply Finset.sum_congr rfl
      intro i hi
      ring
    _ = _ := by
      simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, norm, mul_one]

/-- The bound applies event by event before averaging over the source. -/
theorem wrong_count {x a gap : ℝ} (hg : 0 ≤ gap)
    (separated : x ≤ a-gap ∨ a+gap ≤ x) : gap^2 ≤ (x-a)^2 := by
  rcases separated with low | high
  · nlinarith [mul_nonneg (show 0 ≤ a-x-gap by linarith) (show 0 ≤ a-x+gap by linarith)]
  · nlinarith [mul_nonneg (show 0 ≤ x-a-gap by linarith) (show 0 ≤ x-a+gap by linarith)]

/-- Both smaller and arbitrarily large wrong counts stay at least the
    next-integer gap from the hypothesized quiet probability. -/
theorem natural_count_gap {t : ℝ} (ht : 0 < t) (hone : t < 1)
    {k n : ℕ} (different : k ≠ n) :
    (t^n * (1-t))^2 ≤ (t^k - t^n)^2 := by
  have hp : 0 ≤ t^n * (1-t) := mul_nonneg (pow_nonneg ht.le _) (sub_nonneg.mpr hone.le)
  apply wrong_count hp
  rcases lt_or_gt_of_ne different with low | high
  · right
    have before : t^n ≤ t^k := pow_le_pow_of_le_one ht.le hone.le low.le
    have neighbour : t^n ≤ t^k*t := by
      simpa only [pow_succ] using
        (pow_le_pow_of_le_one ht.le hone.le (show k+1 ≤ n from low))
    have gap := mul_le_mul_of_nonneg_right before (sub_nonneg.mpr hone.le)
    linarith
  · left
    have neighbour : t^k ≤ t^n*t := by
      simpa only [pow_succ] using
        (pow_le_pow_of_le_one ht.le hone.le (show n+1 ≤ k from high))
    linarith

/-- For one nonnegatively weighted finite enrollment, two calibrated quiet
    probabilities bound every off-count event, without a cut on its count. -/
theorem off_count_bound {ι : Type*} (s : Finset ι) (w : ι → ℝ) (count : ι → ℕ)
    (n : ℕ) {t first second : ℝ} (ht : 0 < t) (hone : t < 1)
    (nonneg : ∀ i ∈ s, 0 ≤ w i) (norm : ∑ i ∈ s, w i = 1)
    (quiet_first : first = ∑ i ∈ s, w i * t^(count i))
    (quiet_second : second = ∑ i ∈ s, w i * (t^2)^(count i)) :
    (∑ i ∈ s, if count i = n then 0 else w i) ≤
      min 1 ((second - 2*t^n*first + (t^n)^2) / (t^n*(1-t))^2) := by
  have hgap := mul_pos (pow_pos ht n) (sub_pos.mpr hone)
  apply le_min
  · rw [← norm]
    apply Finset.sum_le_sum
    intro i hi
    split
    · exact nonneg i hi
    · exact le_rfl
  · apply (le_div_iff₀ (sq_pos_of_pos hgap)).mpr
    have powers (k : ℕ) : (t^2)^k = (t^k)^2 := by
      rw [← pow_mul, Nat.mul_comm 2 k, pow_mul]
    simp only [quiet_first, quiet_second, powers]
    rw [← quiet_variance s w (fun i => t^(count i)) (t^n) norm, Finset.sum_mul]
    apply Finset.sum_le_sum
    intro i hi
    by_cases eqCount : count i = n
    · simp [eqCount]
    · simp only [if_neg eqCount]
      exact mul_le_mul_of_nonneg_left (natural_count_gap ht hone eqCount) (nonneg i hi)

end OPH.QuietMultiplicity
