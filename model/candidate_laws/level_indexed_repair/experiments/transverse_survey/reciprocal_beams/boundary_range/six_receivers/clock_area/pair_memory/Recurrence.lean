import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.SourceRecurrence

/-- The probabilities of an odd count of differing bits at the two roots
give the measured parity match under independent source draws. -/
theorem match_rate (t u : ℝ) :
    ((1+t)/2)*((1+u)/2) + ((1-t)/2)*((1-u)/2) = (1+t*u)/2 := by ring

/-- With independently renewed signs, the chance that the first j
comparisons all differ from the first sign is p*q^j + q*p^j.
Weight the jth such occurrence by one j-th of a work unit. -/
theorem mean_harmonic_score {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (total : p+q = 1) :
    HasSum (fun n : ℕ => (p*q^(n+1)+q*p^(n+1))/((n:ℝ)+1))
      (-p*Real.log p-q*Real.log q) := by
  have hp1 : |p| < 1 := by rw [abs_of_pos hp]; linarith
  have hq1 : |q| < 1 := by rw [abs_of_pos hq]; linarith
  have summed := ((Real.hasSum_pow_div_log_of_abs_lt_one hq1).mul_left p).add
    ((Real.hasSum_pow_div_log_of_abs_lt_one hp1).mul_left q)
  rw [show 1-q = p by linarith, show 1-p = q by linarith] at summed
  convert summed using 1
  · funext n
    ring
  · ring

/-- Each sign's geometric waiting law is mixed with its actual frequency.
There are two later source draws in expectation, including the match. -/
theorem later_draws {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (total : p+q = 1) :
    HasSum (fun n : ℕ => p*q^n+q*p^n) 2 := by
  have hp1 : p < 1 := by linarith
  have hq1 : q < 1 := by linarith
  have summed := ((hasSum_geometric_of_lt_one hq.le hq1).mul_left p).add
    ((hasSum_geometric_of_lt_one hp.le hp1).mul_left q)
  rw [show 1-q = p by linarith, show 1-p = q by linarith,
      mul_inv_cancel₀ hp.ne', mul_inv_cancel₀ hq.ne'] at summed
  convert summed using 1
  norm_num

/-- The same summands now count disjoint paid events. The first j science
signs must agree, the next differ, and the independent cap must have
survived to sample j+1 with probability 1/j. One payment is sufficient. -/
theorem one_task_probability {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (total : p+q=1) :
    HasSum (fun k : ℕ => (q*p^(k+1)+p*q^(k+1))/((k:ℝ)+1))
      (-p*Real.log p-q*Real.log q) := by
  simpa only [add_comm (q*_) (p*_)] using (mean_harmonic_score hp hq total)

/-- Expected number of science samples *after the first*, when the bounded
detector stops on observing the first changed sign or its lottery limit. -/
theorem one_task_later_draws {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (total : p+q=1) :
    HasSum (fun k : ℕ => (p^(k+1)+q^(k+1))/((k:ℝ)+1))
      (-Real.log p-Real.log q) := by
  have hp1 : |p| < 1 := by rw [abs_of_pos hp]; linarith
  have hq1 : |q| < 1 := by rw [abs_of_pos hq]; linarith
  have summed := (Real.hasSum_pow_div_log_of_abs_lt_one hp1).add
    (Real.hasSum_pow_div_log_of_abs_lt_one hq1)
  rw [show 1-q = p by linarith, show 1-p = q by linarith] at summed
  convert summed using 1
  · funext k
    ring
  · ring

/-- A pair of fresh comparison answers gives an orientation-independent
fair bit as soon as its two answers differ. -/
theorem opposite_orders (p q : ℝ) : (p*q) = (q*p) := mul_comm p q

end OPH.SourceRecurrence
