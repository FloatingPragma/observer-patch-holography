import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Push

namespace OPH.PaidRelativeSetting

def dot (a b : ℝ × ℝ) : ℝ := a.1*b.1 + a.2*b.2

/-- For three unit scalar phases, at least one unequal pair has real
overlap at least -1/2. The phases need not be equally spaced. -/
theorem some_overlap (a b c : ℝ × ℝ)
    (ha : dot a a = 1) (hb : dot b b = 1) (hc : dot c c = 1) :
    -(1:ℝ)/2 ≤ dot a b ∨ -1/2 ≤ dot b c ∨ -1/2 ≤ dot c a := by
  by_contra! hn
  rcases hn with ⟨hab,hbc,hca⟩
  unfold dot at ha hb hc hab hbc hca
  nlinarith [sq_nonneg (a.1+b.1+c.1), sq_nonneg (a.2+b.2+c.2)]

/-- A common scalar analyzer p=c+d*cos(phase difference) with nonnegative
minimum reading cannot fit the exact paid equality table to error below 1/5. -/
theorem uniform_error {c d e u : ℝ} (gain : 0 ≤ d) (nonnegative : d ≤ c)
    (matched : 1-e ≤ c+d) (somePair : -(1:ℝ)/2 ≤ u) (miss : c+d*u ≤ e) :
    1/5 ≤ e := by
  nlinarith [mul_nonneg gain (show 0 ≤ u+1/2 by linarith)]

end OPH.PaidRelativeSetting
