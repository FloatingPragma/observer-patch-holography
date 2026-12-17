import Mathlib.Combinatorics.SimpleGraph.Metric
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Util.AssertNoSorry

/-! First arrivals count shortest walks by OPH.ObserverReceiptShells.
The guide supplies a walk in the full contact graph. No timing unit is assumed. -/

namespace ReciprocalSeamV5.Radius

variable {V : Type*} {G : SimpleGraph V} {o i j : V}

/-- Absolute difference of two natural counts. -/
def gap (a b : ℕ) := a - b + (b - a)

/-- Any one receiver gives a lower bound. The supplied walk need not be shortest. -/
theorem sandwich (hi : G.Reachable o i) (hj : G.Reachable o j) (p : G.Walk i j) :
    gap (G.dist o i) (G.dist o j) ≤ G.dist i j ∧ G.dist i j ≤ p.length := by
  have h₁ := hi.dist_triangle_left j
  have h₂ := hj.dist_triangle_left i
  rw [SimpleGraph.dist_comm (u := j) (v := i)] at h₂
  exact ⟨by unfold gap; omega, SimpleGraph.dist_le p⟩

/-- A matching count gap excludes even a shorter walk leaving the observed region. -/
theorem exactRadius (hi : G.Reachable o i) (hj : G.Reachable o j) (p : G.Walk i j)
    (matchGap : gap (G.dist o i) (G.dist o j) = p.length) :
    G.dist i j = p.length := by
  obtain ⟨lo, up⟩ := sandwich hi hj p
  exact le_antisymm up (matchGap ▸ lo)

/-- The ball on seats 0 through 8 has two boundary cuts, including cut −1
at full radius. The identity applies to sharp charges in thirds or their means. -/
theorem shellFlux {A : Type*} [AddCommGroup A] (q E : ℤ → A)
    (balance : ∀ j : ℤ, 0 ≤ j → j ≤ 8 → q j = E j - E (j - 1))
    (r : ℕ) (hr : r ≤ 4) :
    ∑ k ∈ Finset.range (2 * r + 1), q (4 - (r : ℤ) + k) =
      E (4 + (r : ℤ)) - E (3 - (r : ℤ)) := by
  let f := fun k : ℕ => E (3 - (r : ℤ) + k)
  refine Eq.trans ?_ ((Finset.sum_range_sub f (2 * r + 1)).trans ?_)
  · apply Finset.sum_congr rfl
    intro k hk
    have := Finset.mem_range.mp hk
    rw [balance _ (by omega) (by omega)]
    unfold f
    congr 2 <;> omega
  · unfold f
    congr 2 <;> omega

assert_no_sorry sandwich
assert_no_sorry exactRadius
assert_no_sorry shellFlux

end ReciprocalSeamV5.Radius
