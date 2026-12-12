import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.WeakOrder

/-- Coordinates in the orthonormal basis of the two partner-conditioned
    products. The off-diagonal entry of the tested Hermitian turn is c + i d. -/
def cost (a c d : ℝ) := a^2 + c^2 + d^2

theorem silent (a c d : ℝ) :
    cost a c d = 0 ↔ a = 0 ∧ c = 0 ∧ d = 0 := by
  unfold cost
  constructor
  · intro h
    refine ⟨?_, ?_, ?_⟩ <;> nlinarith [sq_nonneg a, sq_nonneg c, sq_nonneg d]
  · rintro ⟨rfl, rfl, rfl⟩
    norm_num

theorem pooled (a b c d : ℝ) (h : (cost a c d + cost b c d) / 2 = 0) :
    a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 := by
  unfold cost at h
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
    nlinarith [sq_nonneg a, sq_nonneg b, sq_nonneg c, sq_nonneg d]

/-- A null on either product with a response on the pair fixes the
    *unordered* spectrum. Equating the deployed charges to this spectrum
    is an explicit, separate hypothesis. -/
theorem unit_from_order (a b c d u l : ℝ)
    (one : cost a c d = 0 ∨ cost b c d = 0)
    (other : 0 < cost a c d + cost b c d)
    (trace : u + l = a + b) (det : u*l = a*b - c^2 - d^2) :
    u + l ≠ 0 ∧ ((u = 0 ∧ l = a + b) ∨ (l = 0 ∧ u = a + b)) ∧
    u ≠ (u+l)/2 ∧ l ≠ (u+l)/2 := by
  have hz : u*l = 0 ∧ u+l ≠ 0 := by
    rw [silent, silent] at one
    unfold cost at other
    rcases one with ⟨rfl,rfl,rfl⟩ | ⟨rfl,rfl,rfl⟩ <;>
      constructor <;> nlinarith
  refine ⟨hz.2, ?_⟩
  rcases mul_eq_zero.mp hz.1 with h | h
  · exact ⟨Or.inl ⟨h, by linarith⟩, by intro; apply hz.2; linarith,
            by intro; apply hz.2; linarith⟩
  · exact ⟨Or.inr ⟨h, by linarith⟩, by intro; apply hz.2; linarith,
            by intro; apply hz.2; linarith⟩

end ReciprocalSeam.WeakOrder

#print axioms ReciprocalSeam.WeakOrder.unit_from_order
#print axioms ReciprocalSeam.WeakOrder.pooled
