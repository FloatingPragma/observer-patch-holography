import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Identifiability of the electric contribution of silent stars.
The hypotheses are the mean-count laws on the two disjoint contacts.
The common short frequency branch, efficiency and price convention
remain physical assumptions of the experiment. -/

namespace ReciprocalSeam.StarPrice

open Real

/-- The unmarked and once-marked appearances identify the population
and gate coefficients even when the population was not labelled. -/
theorem counts (h k m μ p s : ℝ) (hh : 0 < h)
    (first : h = μ*p) (second : k = 4*h*(1-s)) (marked : m = 2*h*(1-p)) :
    p = 1 - m/(2*h) ∧ μ = h/p ∧ s = 1 - k/(4*h) := by
  have hp : p ≠ 0 := by
    intro zero
    rw [zero, mul_zero] at first
    exact hh.ne' first
  have a : m/(2*h) = 1-p := by
    apply (div_eq_iff (mul_pos (by norm_num) hh).ne').2
    rw [marked, mul_comm]
  have b : k/(4*h) = 1-s := by
    apply (div_eq_iff (mul_pos (by norm_num) hh).ne').2
    rw [second, mul_comm]
  exact ⟨by linarith only [a], (eq_div_iff hp).2 first.symm, by linarith only [b]⟩

/-- A common squared sine selects a unique short positive frequency. -/
theorem short (w v : ℝ) (wa : 0 < w) (wb : w < π/2)
    (va : 0 < v) (vb : v < π/2) (same : sin w ^ 2 = sin v ^ 2) :
    w = v := by
  have sw := sin_pos_of_pos_of_lt_pi wa (by linarith)
  have sv := sin_pos_of_pos_of_lt_pi va (by linarith)
  apply strictMonoOn_sin.injOn ⟨by linarith, wb.le⟩ ⟨by linarith, vb.le⟩
  apply mul_right_cancel₀ (add_pos sw sv).ne'
  nlinarith only [same]

/-- The signed branch of the electric price is fixed by the sharp
gradient preparation, for which the exchange raises 1 to 9 squares. -/
theorem price (μ s p w d d' : ℝ) (hs : 0 < s) (hd : 0 < d) (hd' : 0 < d')
    (a : d^2*s = (s-p)*w^2) (b : d'^2*s = (s-p)*w^2) :
    3*μ*d/4 = 3*μ*d'/4 := by
  have c := mul_right_cancel₀ hs.ne' (a.trans b.symm)
  have e : d = d' := by
    apply mul_right_cancel₀ (add_pos hd hd').ne'
    nlinarith only [c]
  rw [e]

/-- The third unmarked visit supplies a distinct prediction. -/
theorem third (μ w g : ℝ) :
    μ * (g * sin (3*w))^2 = μ * (g * sin w)^2 * (3 - 4 * sin w ^ 2)^2 := by
  rw [Real.sin_three_mul]
  ring

assert_no_sorry counts
assert_no_sorry short
assert_no_sorry price
assert_no_sorry third

end ReciprocalSeam.StarPrice
