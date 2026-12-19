import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! Conditional algebra for transverse passages. Optical costs, the
observer's calibration and a source implication are separate hypotheses. -/

namespace Thread.TransverseArea

open Finset

/-- Two returns measured by one home. The first includes the outbound
leg and a causal detour from the turnaround back home. -/
theorem one_clock (forward back detour first second δ : ℝ)
    (hde : back ≤ detour) (hfirst : forward + detour ≤ first)
    (h₁ : first ≤ 1 + δ) (h₂ : 2 - 2*δ ≤ second) :
    1 - 3*δ ≤ second - (forward + back) := by
  linarith

/-- The edges need not be a single flight or launched in the order
used for the sum. The permutation balances heads against tails. -/
theorem offset_free {ι : Type*} [Fintype ι] (next : Equiv.Perm ι)
    (cost offset duration : ι → ℝ) (w : ℝ)
    (flight : ∀ i, w * cost i ≤ duration i + offset (next i) - offset i) :
    w * ∑ i, cost i ≤ ∑ i, duration i := by
  have h := sum_le_sum (s := univ) (fun i _ => flight i)
  rw [← mul_sum, sum_sub_distrib, sum_add_distrib, Equiv.sum_comp next offset] at h
  simpa using h

/-- A speed floor and an independent upper bound on excess time are
needed here to get a positive lower endpoint. -/
theorem two_sided (w low high c d v slack : ℝ) (hc : 0 < c) (hd : 0 < d)
    (hv : 0 < v) (speed : w * c ≤ high)
    (wait : low ≤ w * d / v + slack) :
    (low - slack) * v / d ≤ w ∧ w ≤ high / c := by
  constructor
  · rw [div_le_iff₀ hd, ← le_div_iff₀ hv]
    linarith
  · exact (le_div_iff₀ hc).mpr speed

/-- Necessary upper budget if the LOW preparation has a calibrated
radius cap and the same fixed-volume source bound applies. -/
theorem contrast_cap (wLow wHigh U η K source err : ℝ)
    (hη : 0 ≤ η) (hK : 0 ≤ K) (hw : 0 ≤ wLow) (hu : wLow ≤ U)
    (charge : source - err ≤ η * (K*wLow^2 - K*wHigh^2)) :
    source - err ≤ η*(K*U^2) := by
  apply charge.trans
  apply mul_le_mul_of_nonneg_left _ hη
  have h := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hw hu 2) hK
  exact (sub_le_self _ (mul_nonneg hK (sq_nonneg _))).trans h

assert_no_sorry one_clock
assert_no_sorry offset_free
assert_no_sorry two_sided
assert_no_sorry contrast_cap
#print axioms one_clock
#print axioms offset_free
#print axioms two_sided
#print axioms contrast_cap

end Thread.TransverseArea
