import Mathlib.Tactic

namespace PeerPeriod

/-- The gate cycles through its three doors, with any initial phase. Between
successive payments on the same door exactly three issues have occurred. -/
theorem issues_per_turn (first phase steps : ℕ) (pos : 0 < steps)
    (sameDoor : (first + phase + steps) % 3 = (first + phase) % 3)
    (consecutive : ∀ k, 0 < k → k < steps →
      (first + phase + k) % 3 ≠ (first + phase) % 3) : steps = 3 := by
  have next : (first + phase + 3) % 3 = (first + phase) % 3 := by omega
  by_contra h
  have long : 3 < steps := by omega
  exact consecutive 3 (by decide) long next

/-- A local task counter with one pilot grant reads min stock 4. An
unsaturated reading therefore measures stock exactly on the forked cut. -/
theorem priced {s k : ℕ} (h : min s 4 = k) (unsaturated : k < 4) :
    s = k := by omega

/-- Use cuts immediately *after* the two issues. The local stock ledger
recovers the grants during a complete turn, even if the starting stock varies. -/
theorem source_balance {opening closing grants receipts : ℕ}
    (ledger : opening + grants + receipts = closing + 3) :
    (grants : ℤ) = 3 - receipts + closing - opening := by omega

theorem free_clock {opening closing receipts : ℕ}
    (ledger : opening + receipts = closing + 3) (equalStocks : opening = closing) :
    receipts = 3 := by omega

end PeerPeriod
