import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Signs for an observable source comparison

The route counts and spectral matrices are inputs, checked separately
against received records. No identification with stress or area is made.
-/

namespace UnisonLatch.Source

open Real

theorem log_gap : 31/20 * log 2 < log 3 := by
  have h := Real.log_lt_log (by norm_num : (0 : ℝ) < 2^31)
    (by norm_num : (2 : ℝ)^31 < 3^20)
  rw [Real.log_pow, Real.log_pow] at h
  norm_num at h
  linarith

/-- A common binary analyser at each site. The larger regional cut
bounds the smaller one. All three matched directions are included. -/
theorem binary_sign {a b d c : ℝ}
    (ha : 0 ≤ a) (ha' : a ≤ 2 * log 2)
    (hb : 0 ≤ b) (hb' : b ≤ log 2 / 2)
    (gap : d - a ≤ 3/4 * log 2)
    (low : -(3/25) ≤ c) (high : c ≤ 8/5) :
    -log 3 + d - a + c * (b - a) < 0 := by
  have h2 : 0 < log 2 := Real.log_pos (by norm_num)
  rcases le_total c 0 with neg | pos
  · have h := mul_le_mul_of_nonpos_left (show -2 * log 2 ≤ b - a by linarith) neg
    linarith [log_gap, mul_le_mul_of_nonneg_right low h2.le]
  · have h := mul_le_mul_of_nonneg_left (show b - a ≤ log 2 / 2 by linarith) pos
    linarith [log_gap, mul_le_mul_of_nonneg_right high h2.le]

/-- One rank-one contribution to an arbitrary positive response. -/
theorem gram_price {a b d : ℝ} (pivot : 0 < a) (det : 0 ≤ a*d-b^2)
    (u v : ℝ) : 0 ≤ a*u^2 + 2*b*u*v + d*v^2 := by
  apply nonneg_of_mul_nonneg_right _ pivot
  calc
    0 ≤ (a*u + b*v)^2 + (a*d-b^2)*v^2 :=
      add_nonneg (sq_nonneg _) (mul_nonneg det (sq_nonneg _))
    _ = _ := by ring

/-- Extending a weighted prefix minus its terminal price times
the unweighted prefix. Decreasing prices keep this nonnegative. -/
theorem prefix_step {p total old new : ℝ} (nonneg : 0 ≤ p)
    (bound : old*p ≤ total) (drop : new ≤ old) (x : ℝ) :
    new*(p+x) ≤ total + new*x := by
  linarith [mul_le_mul_of_nonneg_right drop nonneg]

theorem separation {s energy : ℝ} (fall : s < 0) (rise : 0 ≤ energy) :
    0 < -s ∧ -s ≤ |s - energy| := by
  constructor
  · linarith
  · linarith [neg_le_abs (s - energy)]

/-- A one-sided finite comparison uses the same volume ceiling.
The slack at the initial cut must be priced. -/
theorem ceiling_loss {s t a b η cap slack : ℝ}
    (start : cap - (s + η*a) ≤ slack)
    (stop : t + η*b ≤ cap) :
    t - s - slack ≤ η*(a-b) := by linarith

/-- Move probability from unequal to equal pairs at fixed marginals.
Arbitrary one-site terms cancel. -/
theorem connected_price (a b c d u v w x : ℝ) :
    ((a + u + w) - (b + u + x) - (c + v + w) + (d + v + x))/2 =
    (a-b-c+d)/2 := by ring

/-- Fair odd transfers fix the correlation price. -/
theorem strict_price {rate strict : ℝ}
    (odd : rate * (1/24) = log 2)
    (same : strict = rate * (1/12)) :
    rate = 24 * log 2 ∧ strict = 2 * log 2 := by
  constructor <;> linarith

assert_no_sorry connected_price
assert_no_sorry strict_price
assert_no_sorry log_gap
assert_no_sorry binary_sign
assert_no_sorry gram_price
assert_no_sorry prefix_step
assert_no_sorry separation
assert_no_sorry ceiling_loss

end UnisonLatch.Source
