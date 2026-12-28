import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace LevelIndexedRepair.PooledWork

/-- A single real report cannot distinguish two permitted pair values more
accurately than half their separation. No additivity of the values is assumed. -/
theorem one_book {lo hi report e : ℝ} (left : |lo-report| ≤ e) (right : |hi-report| ≤ e) :
    |lo-hi|/2 ≤ e := by
  have bound : |lo-hi| ≤ |lo-report| + |hi-report| := by
    rw [abs_sub_comm hi report]
    exact abs_sub_le lo report hi
  linarith

/-- The conditional midpoint attains that bound on both possible accounts. -/
theorem midpoint (a b : ℝ) :
    |a - (a+b)/2| = |a-b|/2 ∧ |b - (a+b)/2| = |a-b|/2 := by
  have ha : a-(a+b)/2 = (a-b)/2 := by linarith
  have hb : b-(a+b)/2 = -((a-b)/2) := by linarith
  rw [ha, hb, abs_neg, abs_div, abs_of_pos (by linarith : (0:ℝ)<2)]
  exact ⟨rfl, rfl⟩

end LevelIndexedRepair.PooledWork
