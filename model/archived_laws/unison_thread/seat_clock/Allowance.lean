import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.ByContra
import Mathlib.Util.AssertNoSorry

/-!
Durations and brackets are hypotheses. The conditional segment bound
comes from Thread.Radar.flat and Thread.Radar.span. No causal
comparison or elapsed time is inferred by this arithmetic.
-/

namespace Thread.Allowance

theorem tangent {u v n : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (budget : n^2 ≤ u*v) (d : ℝ) :
    2*n*d ≤ u + d^2*v := by
  have h : 0 ≤ d^2*v := mul_nonneg (sq_nonneg d) hv
  have hs : 0 ≤ (u + d^2*v)^2 - (2*n*d)^2 := by
    nlinarith only [sq_nonneg (u - d^2*v),
      mul_nonneg (sub_nonneg.mpr budget) (sq_nonneg d)]
  by_contra! ht
  nlinarith only [hs, mul_pos (sub_pos.mpr ht)
    (show 0 < 2*n*d + (u+d^2*v) by linarith)]

/-- At 27,28,33 use the separate lower bounds for the two returns.
The total duration bound alone is weaker. -/
theorem triple {h u v x y : ℝ}
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (first : (1:ℝ)^2 ≤ u*v) (next : (5:ℝ)^2 ≤ x*y)
    (past : u+x ≤ 2+2*h) (future : v+y ≤ 5+2*h)
    (last : y ≤ 3+2*h) : 1.40296855 < h := by
  linarith only [tangent hu hv first (1/2), tangent hx hy next 0.86119,
    past, future, last]

theorem pair {h u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (span : (9:ℝ)^2 ≤ u*v)
    (past : u ≤ 2+2*h) (future : v ≤ 8+2*h) : 2.24341649 < h := by
  have cap := mul_le_mul past future hv (hu.trans past)
  by_contra! small
  have h₀ : 0 ≤ 2+2*h := hu.trans past
  have hit := mul_le_mul (show 2+2*h ≤ 2+2*(2.24341649:ℝ) by linarith)
    (show 8+2*h ≤ 8+2*(2.24341649:ℝ) by linarith) (hv.trans future)
    (show (0:ℝ) ≤ 2+2*2.24341649 by linarith)
  linarith only [span,cap,hit]

/-- A short past increment forces increasing radius. Interchange the
two coordinates for the decreasing case. -/
theorem direction {u v n : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (budget : n^2 ≤ u*v) (short : u < n) : u < v := by
  linarith only [tangent hu hv budget 1, short]

theorem reversal {h u v x y : ℝ} (tight : h < 1.5)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (outward : (9:ℝ)^2 ≤ u*v) (inward : (14:ℝ)^2 ≤ x*y)
    (past : u ≤ 6+2*h) (future : y ≤ 11+2*h) :
    u < v ∧ y < x := by
  exact ⟨direction hu hv outward (by linarith),
    direction hy hx (show (14:ℝ)^2 ≤ y*x by rw [mul_comm y] ; exact inward)
    (by linarith)⟩

assert_no_sorry tangent
assert_no_sorry triple
assert_no_sorry pair
assert_no_sorry reversal

end Thread.Allowance
