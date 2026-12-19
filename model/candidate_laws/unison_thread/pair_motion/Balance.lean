import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Finite tests on reported launch frequencies and the completion counts
of clock labels. The probabilities and integer ratios are read separately
from the verified settlements. No metric or volume identification here. -/

namespace Thread.PairMotion

/-- Opposite-polarity minus same-polarity frequency of two entries. -/
theorem mixed_entry (a b c d : ℝ) :
    (a * d + b * c) / 2 - (a * c + b * d) / 2 =
    -(a - b) * (c - d) / 2 := by ring

/-- Transfer half the probability from matching to opposite signs per
unit of z. For any product of two affine meter responses the derivative
does not depend on either baseline. Linear combinations give arbitrary
fixed quadratic surveys of the release impulses. -/
theorem quadratic_contrast (x y a b c d : ℝ) :
    ((x+a-b)*(y+c-d) + (x-a+b)*(y-c+d) -
     (x+a+b)*(y+c+d) - (x-a-b)*(y-c-d)) / 4 = -(a*d+b*c) := by ring

/-- The probability of a seal label is its fraction of completions at
the reference. Along every normalized differentiable path through it
the Shannon slope is minus the mean log multiplicity slope. -/
theorem clock_balance {ι : Type} [Fintype ι] (m v : ι → ℝ) (p : ι → ℝ → ℝ)
    (positive : ∀ i, 0 < m i)
    (full : ∀ i, p i 0 = m i / 256)
    (path : ∀ i, HasDerivAt (p i) (v i) 0)
    (norm : ∑ i, v i = 0) :
    HasDerivAt (fun t => ∑ i, Real.negMulLog (p i t))
       (-(∑ i, v i * Real.log (m i))) 0 ∧
    HasDerivAt (fun t => (∑ i, Real.negMulLog (p i t)) +
        ∑ i, p i t * Real.log (m i)) 0 0 := by
  have pos (i : ι) : 0 < p i 0 := by
    rw [full]
    exact div_pos (positive i) (by norm_num)
  have ds := HasDerivAt.fun_sum (u := Finset.univ) (fun i _ =>
    (Real.hasDerivAt_negMulLog (pos i).ne').comp 0 (path i))
  have term (i : ι) :
      (-Real.log (p i 0) - 1) * v i =
        v i * (Real.log 256 - 1) - v i * Real.log (m i) := by
    rw [full, Real.log_div (positive i).ne' (by norm_num)]
    ring
  have entropy : HasDerivAt (fun t => ∑ i, Real.negMulLog (p i t))
       (-(∑ i, v i * Real.log (m i))) 0 := by
    simpa only [Function.comp_def, term, Finset.sum_sub_distrib,
      ← Finset.sum_mul, norm, zero_mul, zero_sub] using ds
  have dk := HasDerivAt.fun_sum (u := Finset.univ) (fun i _ =>
    (path i).mul_const (Real.log (m i)))
  exact ⟨entropy, by simpa only [neg_add_cancel] using entropy.add dk⟩

/-- Use the observed product ratios for the two orientations of 1591014.
One common predicted area derivative cannot balance both clock slopes.
The conversion coefficient is unrestricted. -/
theorem reversal
    (u v area price : ℝ)
    (direct : 256 * u = Real.log 302372721850814952197704079743826163 -
                          Real.log 2055208960000000000)
    (reverse : 256 * v = Real.log 187570506627 -
                           Real.log 122070312500000000) :
    0 < u ∧ v < 0 ∧ ¬ (u + price * area = 0 ∧ v + price * area = 0) := by
  have h := Real.log_lt_log (show (0:ℝ) < 2055208960000000000 by norm_num)
    (show (2055208960000000000:ℝ) < 302372721850814952197704079743826163 by norm_num)
  have k := Real.log_lt_log (show (0:ℝ) < 187570506627 by norm_num)
    (show (187570506627:ℝ) < 122070312500000000 by norm_num)
  have hu : 0 < u := by linarith
  have hv : v < 0 := by linarith
  refine ⟨hu, hv, ?_⟩
  rintro ⟨a, b⟩
  linarith

assert_no_sorry mixed_entry
assert_no_sorry quadratic_contrast
assert_no_sorry clock_balance
assert_no_sorry reversal
#print axioms clock_balance
#print axioms reversal

end Thread.PairMotion
