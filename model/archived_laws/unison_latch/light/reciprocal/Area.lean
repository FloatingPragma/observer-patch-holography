import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# A single probability variation at home 8

At 37–9–11–8, mix the vacancy at 9 with the all-single preparation.
The five joint reports have weights 1−q and four copies of q/4. The
quiet report at 8 groups the first three. This weighting and the
alphabet come from the separate encounter comparison. The claims below
concern this path only. A physical area instrument and a fixed-volume
identification would require independent evidence.
-/

namespace UnisonLatch.ReciprocalArea

noncomputable def quiet (q : ℝ) : ℝ := 1 - q / 2
noncomputable def branch (q : ℝ) : ℝ := q / 4

noncomputable def entropy (q : ℝ) : ℝ :=
  Real.negMulLog (quiet q) + Real.negMulLog (branch q) + Real.negMulLog (branch q)

noncomputable def mean (a₀ a₁ a₂ q : ℝ) : ℝ :=
  quiet q * a₀ + branch q * a₁ + branch q * a₂

noncomputable def capacity : ℝ → ℝ := mean (Real.log 3) (Real.log 1) (Real.log 1)

theorem reference : quiet (4/5) = 3/5 ∧ branch (4/5) = 1/5 := by
  norm_num [quiet, branch]

theorem quiet_slope : HasDerivAt quiet (-(1/2)) (4/5) := by
  simpa [quiet] using ((hasDerivAt_id (4/5 : ℝ)).div_const 2).const_sub 1

theorem branch_slope : HasDerivAt branch (1/4) (4/5) := by
  simpa [branch] using (hasDerivAt_id (4/5 : ℝ)).div_const 4

theorem entropy_slope : HasDerivAt entropy (Real.log 3 / 2) (4/5) := by
  have x := (Real.hasDerivAt_negMulLog
    (show quiet (4/5) ≠ 0 by rw [reference.1]; norm_num)).comp (4/5) quiet_slope
  have y := (Real.hasDerivAt_negMulLog
    (show branch (4/5) ≠ 0 by rw [reference.2]; norm_num)).comp (4/5) branch_slope
  convert (x.add y).add y using 1
  rw [reference.1, reference.2, Real.log_div (by norm_num) (by norm_num),
      Real.log_div (by norm_num) (by norm_num), Real.log_one]
  ring

theorem mean_slope (a₀ a₁ a₂ : ℝ) :
    HasDerivAt (mean a₀ a₁ a₂) (-(a₀ - (a₁ + a₂)/2)/2) (4/5) := by
  convert ((quiet_slope.mul_const a₀).add (branch_slope.mul_const a₁)).add
    (branch_slope.mul_const a₂) using 1
  ring

theorem capacity_slope : HasDerivAt capacity (-(Real.log 3 / 2)) (4/5) := by
  simpa [capacity, neg_div] using mean_slope (Real.log 3) (Real.log 1) (Real.log 1)

/-- A fixed number for each of the three inside reports. No identification
of any of these numbers with a log multiplicity is assumed. -/
theorem contrast_iff (η a₀ a₁ a₂ : ℝ) :
    deriv entropy (4/5) + η * deriv (mean a₀ a₁ a₂) (4/5) = 0 ↔
      η * (a₀ - (a₁ + a₂)/2) = Real.log 3 := by
  rw [entropy_slope.deriv, (mean_slope a₀ a₁ a₂).deriv]
  constructor <;> intro h <;> linarith

/-- Mix two preparations with fixed conditional means. Each class can
contain further distinguishable outcomes beyond home 8's three words. -/
theorem class_mean_iff (η mean_single mean_vacancy : ℝ) :
    deriv entropy (4/5) +
      η * deriv (fun q : ℝ => (1-q)*mean_single + q*mean_vacancy) (4/5) = 0 ↔
      2 * η * (mean_single - mean_vacancy) = Real.log 3 := by
  have t := hasDerivAt_id (4/5 : ℝ)
  have h : HasDerivAt (fun q : ℝ => (1-q)*mean_single + q*mean_vacancy)
      (-1 * mean_single + 1 * mean_vacancy) (4/5) :=
    ((t.const_sub 1).mul_const mean_single).add (t.mul_const mean_vacancy)
  rw [entropy_slope.deriv, h.deriv]
  constructor <;> intro eq <;> linarith

/-- The extra reservoir index gives outside counts (9,4,4). Enlarging
that alphabet preserves the inside probabilities but breaks balance. -/
theorem reservoir_slope :
    HasDerivAt (fun q => entropy q + mean (Real.log 9) (Real.log 4) (Real.log 4) q)
      (Real.log (4/3) / 2) (4/5) ∧ 0 < Real.log (4/3) / 2 := by
  refine ⟨?_, div_pos (Real.log_pos (by norm_num)) (by norm_num)⟩
  convert entropy_slope.add (mean_slope (Real.log 9) (Real.log 4) (Real.log 4)) using 1
  rw [Real.log_div (by norm_num) (by norm_num), show (9 : ℝ) = 3 * 3 by norm_num,
    Real.log_mul (by norm_num) (by norm_num)]
  ring

/-- A separate differentiable area reading supplies its own response
coefficient as a hypothesis. -/
theorem response_iff {area : ℝ → ℝ} {η F α : ℝ}
    (response : HasDerivAt area (-(F * α)) (4/5)) :
    deriv entropy (4/5) + η * deriv area (4/5) = 0 ↔
      2 * η * F * α = Real.log 3 := by
  rw [entropy_slope.deriv, response.deriv]
  constructor <;> intro h <;> linarith

theorem positive_response {area : ℝ → ℝ} {η F α : ℝ} (gain : 0 < η) (factor : 0 < F)
    (response : HasDerivAt area (-(F * α)) (4/5))
    (balance : deriv entropy (4/5) + η * deriv area (4/5) = 0) : 0 < α := by
  have h := (response_iff response).mp balance
  by_contra! hn
  have hp := mul_pos (mul_pos (show (0 : ℝ) < 2 by norm_num) gain) factor
  have hl : 0 < Real.log 3 := Real.log_pos (by norm_num)
  exact hl.not_ge (h ▸ mul_nonpos_of_nonneg_of_nonpos hp.le hn)

/-- Separate residual bounds for the balance and the independent meter. -/
theorem response_error {A η F α ε δ : ℝ} (gain : 0 ≤ η)
    (balance : |deriv entropy (4/5) + η * A| ≤ ε)
    (meter : |A + F * α| ≤ δ) :
    |2 * η * F * α - Real.log 3| ≤ 2 * (ε + η * δ) := by
  rw [entropy_slope.deriv] at balance
  rcases abs_le.mp balance with ⟨h₁, h₂⟩
  rcases abs_le.mp meter with ⟨h₃, h₄⟩
  apply abs_le.mpr
  constructor <;> linarith [mul_le_mul_of_nonneg_left h₃ gain,
    mul_le_mul_of_nonneg_left h₄ gain]

assert_no_sorry reference
assert_no_sorry quiet_slope
assert_no_sorry branch_slope
assert_no_sorry entropy_slope
assert_no_sorry mean_slope
assert_no_sorry capacity_slope
assert_no_sorry contrast_iff
assert_no_sorry class_mean_iff
assert_no_sorry reservoir_slope
assert_no_sorry response_iff
assert_no_sorry positive_response
assert_no_sorry response_error

end UnisonLatch.ReciprocalArea
