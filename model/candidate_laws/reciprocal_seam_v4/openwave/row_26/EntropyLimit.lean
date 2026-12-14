import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A universal constraint on the downward entropy slope of a finite report.
Work on the support of the reference. A new answer outside that support
would give an infinite upward slope for mixing. -/

namespace ReciprocalSeam.EntropyLimit

open Real Finset

theorem one_slot {x m b : ℝ} (hx : 0 < x) (hm : 0 < m) :
    x * (log m - log x) ≤ m / exp (1+b) + b*x := by
  have h := mul_le_mul_of_nonneg_left
    (log_le_sub_one_of_pos (div_pos (div_pos hm (exp_pos (1+b))) hx)) hx.le
  rw [log_div (div_pos hm (exp_pos (1+b))).ne' hx.ne',
      log_div hm.ne' (exp_pos _).ne', log_exp, mul_sub, mul_sub, mul_sub,
      mul_div_cancel₀ _ hx.ne'] at h
  linarith

variable {α : Type} [DecidableEq α]

/-- k maximizes the reference probability on the report alphabet s. -/
theorem slope_limit (s : Finset α) (k : α) (p q : α → ℝ) (b : ℝ)
    (hk : k ∈ s) (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (psum : ∑ i ∈ s, p i = 1) (qsum : ∑ i ∈ s, q i = 1)
    (hmax : ∀ i ∈ s, p i ≤ p k)
    (budget : ((s.erase k).card : ℝ) ≤ b * exp (1+b)) :
    ∑ i ∈ s, (q i - p i) * log (p i) ≤ b := by
  have hm := hp k hk
  have hq' : ∑ i ∈ s, q i * log (p i) ≤ log (p k) := by
    calc
      _ ≤ ∑ i ∈ s, q i * log (p k) :=
        sum_le_sum fun i hi => mul_le_mul_of_nonneg_left
          (log_le_log (hp i hi) (hmax i hi)) (hq i hi)
      _ = _ := by rw [← sum_mul, qsum, one_mul]
  have hcap : ((s.erase k).card : ℝ) * (p k / exp (1+b)) ≤ b * p k := by
    rw [← mul_div_assoc, div_le_iff₀ (exp_pos _)]
    nlinarith [mul_le_mul_of_nonneg_right budget hm.le]
  have hrem : (∑ i ∈ s.erase k, p i) + p k = 1 := by
    rw [sum_erase_add _ _ hk, psum]
  calc
    _ ≤ ∑ i ∈ s, p i * (log (p k) - log (p i)) := by
      simp only [sub_mul, mul_sub, sum_sub_distrib, ← sum_mul, psum, one_mul]
      linarith
    _ = ∑ i ∈ s.erase k, p i * (log (p k) - log (p i)) := by
      rw [← sum_erase_add _ _ hk]
      simp
    _ ≤ ∑ i ∈ s.erase k, (p k / exp (1+b) + b*p i) :=
      sum_le_sum fun i hi => one_slot (hp i (mem_of_mem_erase hi)) hm
    _ ≤ b := by
      rw [sum_add_distrib, sum_const, nsmul_eq_mul, ← mul_sum]
      linarith [congrArg (fun t : ℝ => b*t) hrem]

assert_no_sorry slope_limit

end ReciprocalSeam.EntropyLimit
