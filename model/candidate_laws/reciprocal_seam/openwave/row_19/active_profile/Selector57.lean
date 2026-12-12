import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-!
Detector selection under one optical control. The signed channel, the
sharp alphabet and entropy invariance at fixed optical probabilities
are hypotheses. No value of the entropy-to-area coefficient is given.
-/

set_option autoImplicit false

namespace Selector57

open Real Finset

/-- The two neutral substitutions suppress every non-majority load pair
in the two open masks. The singleton expressions cover the blank mask. -/
theorem neutral_shift (t : ℝ) (pos : 0 < t) (below : t < 1) :
    (1-t)^2 < 1 ∧ (1-t)*(5+2*t) < 5 ∧
    25 < (5+2*t)^2 ∧ 1-t < 1 ∧ 5 < 5+2*t := by
  have h : 0 < t * (1-t) := mul_pos pos (sub_pos.mpr below)
  have z : 0 ≤ t^2 := sq_nonneg t
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> nlinarith

/-- f i denotes the letter of i's signed sector containing its majority
sharp atom. A non-majority letter loses weight and is strictly smaller.
The gate equality is the zero variation of each sector mass weighted by
the common log probability of its majority letter. Invariance of code
entropy then forbids every split inside a signed sector. -/
theorem unique_code {I : Type*} [Fintype I]
    (p d : I → ℝ) (f : I → I)
    (support : ∀ i, 0 < p i)
    (majority : ∀ i, i ≠ f i → p i < p (f i))
    (shift : ∀ i, i ≠ f i → d i < 0)
    (gate : ∑ i, d i * log (p (f i)) = 0)
    (invariant : ∑ i, d i * log (p i) = 0) :
    ∀ i, i = f i := by
  have strict (i : I) (h : i ≠ f i) :
      0 < d i * (log (p i) - log (p (f i))) :=
    mul_pos_of_neg_of_neg (shift i h)
      (sub_neg.mpr (Real.log_lt_log (support i) (majority i h)))
  have nn (i : I) (_ : i ∈ univ) :
      0 ≤ d i * (log (p i) - log (p (f i))) := by
    by_cases h : i = f i
    · rw [← h, sub_self, mul_zero]
    · exact (strict i h).le
  have total : ∑ i, d i * (log (p i) - log (p (f i))) = 0 := by
    simp only [mul_sub, sum_sub_distrib, invariant, gate, sub_zero]
  intro i
  by_contra ne
  exact (strict i ne).ne' ((sum_eq_zero_iff_of_nonneg nn).1 total i (mem_univ i))

/-- The surviving route letters give this first variation for any
change in their probabilities, including an asymmetric one. -/
theorem optical_slope (dx dy dz : ℝ) (mass : dx+dy+dz = 0) :
    -(dx * log (1/15) + dy * log (7/15) + dz * log (7/15)) = dx * log 7 := by
  rw [log_div (by norm_num : (1:ℝ) ≠ 0) (by norm_num),
      log_div (by norm_num : (7:ℝ) ≠ 0) (by norm_num), log_one]
  linear_combination (log 15 - log 7) * mass

assert_no_sorry neutral_shift
assert_no_sorry unique_code
assert_no_sorry optical_slope
#print axioms neutral_shift
#print axioms unique_code
#print axioms optical_slope

end Selector57
