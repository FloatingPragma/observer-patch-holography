import Std.Tactic

/-! Payments at a source receiving three replies per round and the stocks
of its neighbours in the uniform stock-four comparison. -/
namespace OPH.UniformSource

def pay (stock : Nat) : Nat := min 3 (stock - 1)

def nextStock (stock : Nat) : Nat := stock - pay stock + 3

def balance (stock : Nat) : Nat → Nat
  | 0 => stock
  | round + 1 => nextStock (balance stock round)

theorem regular (stock : Nat) (full : 4 ≤ stock) :
    pay stock = 3 ∧ nextStock stock = stock := by
  have three : 3 ≤ stock - 1 := by omega
  have count : pay stock = 3 := Nat.min_eq_left three
  refine ⟨count, ?_⟩
  unfold nextStock
  rw [count]
  omega

theorem readyAfterTwo (stock : Nat) : 4 ≤ nextStock (nextStock stock) := by
  by_cases h : 4 ≤ stock
  · simpa [(regular stock h).2] using h
  · have small : stock = 0 ∨ stock = 1 ∨ stock = 2 ∨ stock = 3 := by omega
    rcases small with h | h | h | h <;> subst stock <;> decide

theorem saturated (stock round : Nat) : 4 ≤ balance stock (round + 2) := by
  induction round with
  | zero => exact readyAfterTwo stock
  | succ r ih =>
    change 4 ≤ nextStock (balance stock (r + 2))
    rwa [(regular _ ih).2]

theorem fullDoorTurn (stock round : Nat) : pay (balance stock (round + 2)) = 3 :=
  (regular _ (saturated stock round)).1

/-- Each side misses at most the first two transfers. A neighbour with
that total deficit before its visit can still pay all three sides. -/
theorem neighbourPays (missed : Nat) (bound : missed ≤ 2) : pay (7 - missed) = 3 :=
  (regular _ (by omega)).1

end OPH.UniformSource
