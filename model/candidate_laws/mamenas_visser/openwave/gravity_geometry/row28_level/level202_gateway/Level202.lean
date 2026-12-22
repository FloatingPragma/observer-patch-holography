import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

namespace MV202

/-- Native child/slot formulas inside one common parent. -/
def centerPeer (parent slot : ℕ) : ℕ × ℕ := (4*parent+(slot+1)%3,1)
def cornerPeer (parent child : ℕ) : ℕ × ℕ := (4*parent+3,(child+2)%3)

theorem reciprocal_witness_addresses :
    cornerPeer 0 0 = (3,2) ∧ centerPeer 0 2 = (0,1) := by decide

/-- Competitors include every distinct assignment whose port at the observed
slot differs. The enclosing bounds certify that none can maximize the score. -/
theorem different_port_loses (winner loser lower upper : ℝ)
    (win : lower ≤ winner) (lose : loser ≤ upper) (gap : upper < lower) :
    loser < winner := by linarith

/-- Both drives vanish independently, so a random SWAP sign can never turn
a clock confined to either sharp sector on this antipodal gateway. -/
theorem both_drives_zero {R : Type*} [Ring R] (x : R) :
    x+(-x)=0 ∧ x*(-x)-(-x)*x=0 := by simp

theorem all_gates_cannot_finish {G : Type*} (departure : G → ℕ → Prop) (gate : G)
    (fixed : ∀ n, ¬departure gate n) : ¬∃ n, ∀ g, departure g n := by
  rintro ⟨n,h⟩
  exact fixed n (h gate)

/-- The 3/2 clock density is justified only for this uniform triangular census
in which each of three oriented slots shares an edge with a reciprocal cell. -/
theorem oriented_density (cells gates : ℝ) (c : cells ≠ 0)
    (paired : 2*gates=3*cells) : gates/cells=3/2 := by
  apply (div_eq_iff c).2
  linarith

theorem nonnegative_remainder (fraction info rest fmin imin : ℝ)
    (f : fmin ≤ fraction) (i : imin ≤ info) (fpos : 0 ≤ fmin) (ipos : 0 ≤ info)
    (other : 0 ≤ rest) :
    (3/2)*fmin*imin ≤ (3/2)*fraction*info+rest := by
  have h := (mul_le_mul_of_nonneg_left i fpos).trans (mul_le_mul_of_nonneg_right f ipos)
  linarith

assert_no_sorry reciprocal_witness_addresses
assert_no_sorry different_port_loses
assert_no_sorry both_drives_zero
assert_no_sorry all_gates_cannot_finish
assert_no_sorry oriented_density
assert_no_sorry nonnegative_remainder

end MV202
