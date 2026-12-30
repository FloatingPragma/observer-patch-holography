import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.PaidClockResponse
open scoped BigOperators

/-- Correct each payment's potential change by one unit at the clock's site.
The three corrected increments sum to zero under the measured Poisson equation. -/
theorem three_directions (v a b c unit : ℝ) (law : 3*v - (a+b+c) = 3*unit) :
    (a-v+unit)+(b-v+unit)+(c-v+unit)=0 := by linarith

theorem skip_turns (a b c rest : ℝ) (turns : ℕ) (zero : a+b+c=0) :
    (turns:ℝ)*(a+b+c)+rest=rest := by simp [zero]

/-- The same bound on individual door increments bounds a remaining pair. -/
theorem pair_bound (a b c bound : ℝ) (zero : a+b+c=0) (hc : |c|≤bound) :
    |a+b|≤bound := by
  have equality : a+b = -c := by linarith
  simpa [equality] using hc

/-- Sum the corrected signed payments. The endpoint moment is measured
change in stored work minus the known admitted work. -/
theorem counted_issues {E : Type*} [Fintype E]
    (f delta originIndicator : E → ℝ) (stored admitted residues : ℝ)
    (balance : ∑ e, f e * delta e = stored - admitted)
    (turns : ∑ e, f e * (delta e + originIndicator e) = residues) :
    (∑ e, f e * originIndicator e) = admitted - stored + residues := by
  simp only [mul_add, Finset.sum_add_distrib] at turns
  linarith

theorem counted_receipts (issues credits paidHere keptHere admitted stored remainder : ℝ)
    (balance : keptHere = paidHere + credits - issues)
    (count : issues = admitted - stored + remainder) :
    credits = admitted - paidHere - (stored-keptHere) + remainder := by linarith

/-- A bounded endpoint/turn term shrinks per purchased unit. -/
theorem rate_error (ticks n gain residual bound : ℝ) (positive : 0 < n)
    (identity : ticks = n*gain + residual) (bounded : |residual| ≤ bound) :
    |ticks/n-gain| ≤ bound/n := by
  have h : ticks/n-gain = residual/n := by
    field_simp
    linarith
  rw [h, abs_div, abs_of_pos positive]
  exact div_le_div_of_nonneg_right bounded positive.le

/-- The first proposed extra issue cannot be payable if the same payer
has exhausted the comparison count and all its incoming stacks are behind. -/
theorem no_first_excess (start incoming compared issued : ℤ)
    (le : incoming ≤ compared) (stopped : start + compared - issued ≤ 1) :
    start + incoming - issued < 2 := by omega

/-- At a maintained vacancy q there is no issue. Its bought response
therefore determines the number W captured, including the finite turn term. -/
theorem retained_profile (n W pq qq yq Rq Ry deficit : ℝ) (pos : 0 < qq)
    (capture : 0 = n*pq-W*qq+Rq) (reading : deficit = W*yq+Ry) :
    W = (n*pq+Rq)/qq ∧ deficit = n*(pq/qq)*yq + Rq/qq*yq+Ry := by
  constructor
  · apply (eq_div_iff pos.ne').2
    linarith
  · field_simp
    nlinarith [congrArg (fun x : ℝ => x * yq) capture]

assert_no_sorry three_directions
assert_no_sorry skip_turns
assert_no_sorry pair_bound
assert_no_sorry counted_issues
assert_no_sorry counted_receipts
assert_no_sorry rate_error
assert_no_sorry no_first_excess
assert_no_sorry retained_profile
end OPH.PaidClockResponse
