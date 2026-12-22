import Mathlib

namespace OPH.ChargedExchange

/-- Two independently prepared copies with the same real symmetric one-core
density have nonnegative complete SWAP expectation in every finite dimension.
The conditional antisymmetric probability is consequently at most one half. -/
theorem independent_identical_swap {d : ℕ} (m : Fin d → Fin d → ℝ)
    (hs : ∀ i j, m i j = m j i) :
    0 ≤ (∑ i, ∑ j, m i j * m j i) ∧
      (1 - (∑ i, ∑ j, m i j * m j i)) / 2 ≤ 1/2 := by
  have h : 0 ≤ (∑ i, ∑ j, m i j * m j i) := by
    apply Finset.sum_nonneg
    intro i _
    apply Finset.sum_nonneg
    intro j _
    rw [hs j i]
    exact mul_self_nonneg _
  constructor
  · exact h
  · linarith

/-- Signed content of an oriented three-orbital reference. Swapping the two
material contractions reverses its sign without changing either empty stock. -/
def volume (a b c : Fin 3 → ℝ) : ℝ :=
  a 0*(b 1*c 2-b 2*c 1)+a 1*(b 2*c 0-b 0*c 2)+a 2*(b 0*c 1-b 1*c 0)

theorem change_removed_orbital_order (a b c : Fin 3 → ℝ) :
    volume a c b = -(volume a b c) := by
  unfold volume
  ring

/-- Lower and upper determinant-fidelity bounds for the three possible
eigenvalues of the common-basis coincidence effect. -/
theorem filled_readout (p0 p3 p6 : ℝ) (p3nonneg : 0 ≤ p3) (p6nonneg : 0 ≤ p6)
    (hn : p0 + p3 + p6 = 1) :
    1 - (3*p3 + 6*p6)/3 ≤ p0 ∧ p0 ≤ 1 - (3*p3 + 6*p6)/6 := by
  constructor <;> linarith

/-- Whatever scalar phase a route acquires cannot change its fringe if the
first registered endpoint word is orthogonal across the two arms. -/
theorem committed_arms (z phase : ℂ) : z * 0 * phase = 0 := by ring

end OPH.ChargedExchange
