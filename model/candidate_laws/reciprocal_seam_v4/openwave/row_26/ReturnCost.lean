import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Finite scalar certificate after expansion of a closed sequence of contacts
in the eigenbasis of each step. No generator or geometry is inferred by fiat. -/

namespace ReciprocalSeam.ReturnCost
open Finset

/-- A phase step of nonnegative action x, weighted by a diagonal amplitude
of the preceding unitary in this basis. -/
theorem step {x : ℝ} (hx : 0 ≤ x) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    ((1 - Complex.exp (Complex.I * ↑(-x))) * z).re ≤ x := by
  apply (Complex.re_le_norm _).trans
  rw [norm_mul, norm_sub_rev]
  have h := Real.norm_exp_I_mul_ofReal_sub_one_le (x := -x)
  rw [Real.norm_eq_abs, abs_neg, abs_of_nonneg hx] at h
  exact (mul_le_mul h hz (norm_nonneg _) hx).trans (by simp)

/-- d is the number of words. The trace change telescopes over step and mode.
p is the probability the complete word repeats in the uniform trial. -/
theorem floor {α : Type} (s : Finset α) (t : α → ℝ) (z : α → ℂ)
    (ht : ∀ i ∈ s, 0 ≤ t i) (hz : ∀ i ∈ s, ‖z i‖ ≤ 1)
    {d u p w : ℝ} (hd : 0 < d)
    (tel : d * (1-u) =
      ∑ i ∈ s, ((1 - Complex.exp (Complex.I * ↑(-(t i)))) * z i).re)
    (repeatBound : u^2 ≤ p) (reading : p ≤ 16/81)
    (mix : (177/640) * (∑ i ∈ s, t i) ≤ d*w) : 59/384 ≤ w := by
  have h : d*(1-u) ≤ ∑ i ∈ s, t i := by
    rw [tel]
    exact sum_le_sum fun i hi => step (ht i hi) (hz i hi)
  have hu : u ≤ 4/9 := by nlinarith
  apply le_of_mul_le_mul_left _ hd
  linarith [mul_le_mul_of_nonneg_left hu hd.le]

/-- The conversion z=L/τ only enters if the integrated action w really is
2τ times the same energy as in the exterior cap. -/
theorem ceiling {z w : ℝ} (cost : 59/384 ≤ w)
    (cap : z*w ≤ Real.log 2 / (40 * Real.pi)) : z < 36/1000 := by
  by_contra! h
  have r := mul_le_mul h cost (by norm_num) (by linarith)
  have q := (le_div_iff₀ (by positivity : 0 < 40 * Real.pi)).mp (r.trans cap)
  linarith [Real.pi_gt_d4, Real.log_two_lt_d9]

assert_no_sorry step
assert_no_sorry floor
assert_no_sorry ceiling

end ReciprocalSeam.ReturnCost
