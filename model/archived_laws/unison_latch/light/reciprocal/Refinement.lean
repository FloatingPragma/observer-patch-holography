import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Entropy depends on which reports a receiver distinguishes

For the home 8 preparation, q is the vacancy probability, 0 < q < 1.
The binary report distinguishes an incident exchange from quiet.
The word splits only the incident branch, the pair splits both branches.
The identities extend algebraically beyond the probability domain.
The experiment must establish the report probabilities independently.
-/

namespace UnisonLatch.Refinement

open Real (negMulLog)

noncomputable def incident (q : ℝ) : ℝ := q / 2

noncomputable def binary (q : ℝ) : ℝ :=
  negMulLog (1 - incident q) + negMulLog (incident q)

noncomputable def word (q : ℝ) : ℝ :=
  negMulLog (1 - incident q) + negMulLog (incident q / 2) + negMulLog (incident q / 2)

noncomputable def pair (q : ℝ) : ℝ :=
  negMulLog ((1 - incident q) / 2) + negMulLog ((1 - incident q) / 2) +
  negMulLog (incident q / 2) + negMulLog (incident q / 2)

theorem halves (x : ℝ) :
    negMulLog (x/2) + negMulLog (x/2) = negMulLog x + x * Real.log 2 := by
  have h : negMulLog (1/2) = Real.log 2 / 2 := by
    unfold Real.negMulLog
    rw [Real.log_div (by norm_num) (by norm_num), Real.log_one]
    ring
  rw [show x/2 = x*(1/2) by ring, Real.negMulLog_mul, h]
  ring

theorem word_eq (q : ℝ) : word q = binary q + incident q * Real.log 2 := by
  unfold word binary
  rw [add_assoc, halves]
  ring

theorem pair_eq (q : ℝ) : pair q = binary q + Real.log 2 := by
  unfold pair binary
  rw [add_assoc, halves, halves]
  ring

theorem incident_slope : HasDerivAt incident (1/2) (4/5) := by
  simpa [incident] using (hasDerivAt_id (4/5 : ℝ)).div_const 2

theorem binary_slope : HasDerivAt binary (Real.log (3/2) / 2) (4/5) := by
  have a := (Real.hasDerivAt_negMulLog
    (show 1 - incident (4/5) ≠ 0 by norm_num [incident])).comp (4/5)
      (incident_slope.const_sub 1)
  have b := (Real.hasDerivAt_negMulLog
    (show incident (4/5) ≠ 0 by norm_num [incident])).comp (4/5) incident_slope
  convert a.add b using 1
  rw [show 1 - incident (4/5) = 3/5 by norm_num [incident],
      show incident (4/5) = 2/5 by norm_num [incident],
      Real.log_div (by norm_num) (by norm_num), Real.log_div (by norm_num) (by norm_num),
      Real.log_div (by norm_num) (by norm_num)]
  ring

theorem word_slope : HasDerivAt word (Real.log 3 / 2) (4/5) := by
  rw [funext word_eq]
  convert binary_slope.add (incident_slope.mul_const (Real.log 2)) using 1
  rw [Real.log_div (by norm_num) (by norm_num)]
  ring

theorem pair_slope : HasDerivAt pair (Real.log (3/2) / 2) (4/5) := by
  rw [funext pair_eq]
  exact binary_slope.add_const (Real.log 2)

theorem slope_difference :
    deriv word (4/5) - deriv pair (4/5) = Real.log 2 / 2 ∧ 0 < Real.log 2 / 2 := by
  refine ⟨?_, div_pos (Real.log_pos (by norm_num)) (by norm_num)⟩
  rw [word_slope.deriv, pair_slope.deriv, Real.log_div (by norm_num) (by norm_num)]
  ring

/-- Replace only the branch of mass p by a fixed auxiliary distribution. -/
noncomputable def refineOne {n : ℕ} (π : Fin n → ℝ) (H p : ℝ → ℝ) (q : ℝ) : ℝ :=
  H q - negMulLog (p q) + ∑ i, negMulLog (p q * π i)

theorem refineOne_eq {n : ℕ} {π : Fin n → ℝ} (total : ∑ i, π i = 1)
    (H p : ℝ → ℝ) (q : ℝ) :
    refineOne π H p q = H q + p q * ∑ i, negMulLog (π i) := by
  unfold refineOne
  simp only [Real.negMulLog_mul, Finset.sum_add_distrib, ← Finset.sum_mul,
    ← Finset.mul_sum, total]
  ring

theorem same_slope_iff {n : ℕ} {π : Fin n → ℝ} (total : ∑ i, π i = 1)
    (positive : 0 < ∑ i, negMulLog (π i))
    {H p : ℝ → ℝ} {dH dp q : ℝ} (hH : HasDerivAt H dH q) (hp : HasDerivAt p dp q) :
    deriv (refineOne π H p) q = deriv H q ↔ dp = 0 := by
  have h : HasDerivAt (refineOne π H p) (dH + dp * ∑ i, negMulLog (π i)) q := by
    rw [funext (refineOne_eq total H p)]
    exact hH.add (hp.mul_const _)
  rw [h.deriv, hH.deriv, add_eq_left, mul_eq_zero, or_iff_left positive.ne']

assert_no_sorry halves
assert_no_sorry word_eq
assert_no_sorry pair_eq
assert_no_sorry incident_slope
assert_no_sorry binary_slope
assert_no_sorry word_slope
assert_no_sorry pair_slope
assert_no_sorry slope_difference
assert_no_sorry refineOne_eq
assert_no_sorry same_slope_iff

end UnisonLatch.Refinement
