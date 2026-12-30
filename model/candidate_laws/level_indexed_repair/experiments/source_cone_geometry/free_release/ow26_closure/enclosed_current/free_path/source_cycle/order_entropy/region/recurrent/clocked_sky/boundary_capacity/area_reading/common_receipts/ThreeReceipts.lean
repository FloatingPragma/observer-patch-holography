import Mathlib.Tactic

/-! Each centre issue to a leaf buys exactly its next cyclic issue. An observed
return identifies the door of that issue. The attempt count includes the
returning payment. -/
namespace OPH.LevelIndexedRepair.ThreeReceipts

theorem previous_door_unique (a b attempts : ℕ) (ha : a < 3) (hb : b < 3)
    (h : (a + attempts) % 3 = (b + attempts) % 3) : a = b := by
  omega

theorem three_issues_restore (a : ℕ) : (a + 3) % 3 = a % 3 := by omega

/-- Fixed public data make the same two output probabilities x,y available
    on either half of an equal-prior mixture with different exterior labels. -/
theorem blind_error_at_least_half (x y : ℝ) (h : x + y ≤ 1) :
    (1 - x) / 2 + (1 - y) / 2 ≥ 1 / 2 := by linarith

end OPH.LevelIndexedRepair.ThreeReceipts
