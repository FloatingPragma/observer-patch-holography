import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Residual of the sum of marginal trit entropies, in units of log 2.
The contact recurrence and the norm estimate are physical inputs.
From Lean/ run lake env lean -DwarningAsError=true
  ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ContinuingEntropy.lean -/

namespace ReciprocalSeam.ContinuingEntropy

noncomputable def K (a : ℝ) (x y : ℕ → ℝ) (n : ℕ) : ℝ := x n + a/2 * y n

theorem telescope {a : ℝ} {x y : ℕ → ℝ}
    (hx : x 0 = 1) (hy : y 0 = 0)
    (step : ∀ n, K a x y (n+1) = a*x n/4 + a*y n/2) (N : ℕ) :
    (1-a/4) * (∑ n ∈ Finset.range N, x n) = 1-K a x y N := by
  induction N with
  | zero => simp [K, hx, hy]
  | succ n ih =>
    rw [Finset.sum_range_succ, mul_add, ih, step n]
    unfold K
    ring

/-- For the estimate only the upper bound on the return coefficient is
used. The supplied norm bound is needed only from the second use on. -/
theorem residual {a : ℝ} {x y : ℕ → ℝ} (ha : a ≤ 1)
    (hx : x 0 = 1) (hy : y 0 = 0)
    (step : ∀ n, K a x y (n+1) = a*x n/4 + a*y n/2)
    (bound : ∀ n, 2 ≤ n → (K a x y n)^2 ≤ 35/256) (N : ℕ) :
    1/12 < 1 - (∑ n ∈ Finset.range N, x n)/2 := by
  by_cases hn : 2 ≤ N
  · have h := telescope hx hy step N
    have low : -(3/8) < K a x y N := by
      nlinarith [bound N hn, sq_nonneg (K a x y N + 3/8)]
    by_contra! large
    have pos : 0 ≤ ∑ n ∈ Finset.range N, x n := by linarith
    nlinarith [mul_nonneg (sub_nonneg.mpr ha) pos]
  · have small : N = 0 ∨ N = 1 := by omega
    rcases small with rfl | rfl <;> norm_num [hx]

assert_no_sorry telescope
assert_no_sorry residual

end ReciprocalSeam.ContinuingEntropy
