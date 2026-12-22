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
theorem clock_balance {ι : Type} [Fintype ι] {Z : ℝ} (hZ : 0 < Z)
    (m v : ι → ℝ) (p : ι → ℝ → ℝ)
    (positive : ∀ i, 0 < m i)
    (full : ∀ i, p i 0 = m i / Z)
    (path : ∀ i, HasDerivAt (p i) (v i) 0)
    (norm : ∑ i, v i = 0) :
    HasDerivAt (fun t => ∑ i, Real.negMulLog (p i t))
       (-(∑ i, v i * Real.log (m i))) 0 ∧
    HasDerivAt (fun t => (∑ i, Real.negMulLog (p i t)) +
        ∑ i, p i t * Real.log (m i)) 0 0 := by
  have pos (i : ι) : 0 < p i 0 := by
    rw [full]
    exact div_pos (positive i) hZ
  have ds := HasDerivAt.fun_sum (u := Finset.univ) (fun i _ =>
    (Real.hasDerivAt_negMulLog (pos i).ne').comp 0 (path i))
  have term (i : ι) :
      (-Real.log (p i 0) - 1) * v i =
        v i * (Real.log Z - 1) - v i * Real.log (m i) := by
    rw [full, Real.log_div (positive i).ne' hZ.ne']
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

/-- Measured rows of ballot.json. Each triple is the local seal label
and its multiplicities on the positive and negative sides of the path. -/
def readings : List (ℕ × ℕ × ℕ) :=
  [(19, 40, 44), (20, 20, 16), (31, 28, 50), (43, 30, 41),
   (44, 0, 6), (46, 12, 0), (49, 8, 2), (50, 6, 6),
   (52, 20, 8), (54, 4, 0), (55, 4, 4), (56, 2, 0),
   (58, 2, 4), (59, 8, 9), (60, 0, 1), (61, 16, 10),
   (65, 0, 1), (67, 9, 0), (68, 1, 0), (73, 0, 1),
   (76, 2, 6), (77, 10, 17), (78, 2, 2), (80, 0, 4),
   (84, 16, 10), (85, 4, 0), (102, 1, 0), (105, 0, 1),
   (115, 4, 0), (116, 0, 1), (121, 0, 4), (123, 0, 4),
   (135, 1, 0), (139, 1, 0), (145, 0, 2), (154, 1, 0),
   (169, 0, 2), (170, 2, 0), (182, 1, 0), (201, 1, 0)]

abbrev I := Fin 40
def plus (i : I) := (readings.get i).2.1
def minus (i : I) := (readings.get i).2.2
def count (i : I) := plus i + minus i

set_option maxHeartbeats 1200000 in
theorem census :
    (∀ i, 0 < count i) ∧ (∑ i, plus i) = 256 ∧ (∑ i, minus i) = 256 ∧
    (∏ i, count i ^ plus i) < (∏ i, count i ^ minus i) := by
  decide +kernel

noncomputable def slope (i : I) : ℝ := ((plus i : ℝ) - minus i) / 512
noncomputable def prob (i : I) (z : ℝ) := (count i : ℝ) / 512 + slope i * z
noncomputable def change : ℝ := -(∑ i, slope i * Real.log (count i))

theorem measured_clock :
    0 < change ∧
    HasDerivAt (fun z => ∑ i, Real.negMulLog (prob i z)) change 0 ∧
    HasDerivAt (fun z => (∑ i, Real.negMulLog (prob i z)) +
      ∑ i, prob i z * Real.log (count i)) 0 0 := by
  obtain ⟨pos, hp, hm, cmp⟩ := census
  have positive (i : I) : 0 < (count i : ℝ) := by exact_mod_cast pos i
  have logsum (w : I → ℕ) :
      Real.log ((∏ i, count i ^ w i : ℕ) : ℝ) =
      ∑ i, (w i : ℝ) * Real.log (count i) := by
    rw [Nat.cast_prod, Real.log_prod]
    · simp only [Nat.cast_pow, Real.log_pow]
    · intro i _
      rw [Nat.cast_pow]
      exact pow_ne_zero _ (positive i).ne'
  have comp := Real.log_lt_log
    (show 0 < ((∏ i, count i ^ plus i : ℕ) : ℝ) by
      exact_mod_cast Finset.prod_pos (fun i _ => pow_pos (pos i) (plus i)))
    (show ((∏ i, count i ^ plus i : ℕ) : ℝ) < ((∏ i, count i ^ minus i : ℕ) : ℝ)
        by exact_mod_cast cmp)
  rw [logsum, logsum] at comp
  constructor
  · unfold change slope
    simp only [div_mul_eq_mul_div, sub_mul]
    simp only [div_eq_mul_inv, ← Finset.sum_mul,
      Finset.sum_sub_distrib]
    exact neg_pos.mpr (mul_neg_of_neg_of_pos (sub_neg.mpr comp) (show 0 < (512:ℝ)⁻¹ by norm_num))
  · apply clock_balance (Z := 512) (by norm_num) _ _ prob positive
    · intro i
      simp [prob]
    · intro i
      unfold prob
      simpa only [mul_one] using ((hasDerivAt_id' (0 : ℝ)).const_mul (slope i)).const_add
        ((count i : ℝ) / 512)
    · simp only [slope, div_eq_mul_inv, ← Finset.sum_mul, Finset.sum_sub_distrib, ← Nat.cast_sum, hp, hm,
        sub_self, zero_mul]

/-- Any constant area estimate on this path misses the clock slope. -/
theorem constant_area_fails (η : ℝ) : change + η * 0 ≠ 0 := by
  simpa using measured_clock.1.ne'

assert_no_sorry measured_clock
assert_no_sorry constant_area_fails
#print axioms measured_clock
end Thread.PairMotion
