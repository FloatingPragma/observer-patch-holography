import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two local comparisons. The hypotheses on the amplitudes include the
native equal weights, reciprocity and a fixed even phase. No clock or
electric price is inferred from the squared load. -/

namespace ReciprocalSeamV4.Ties

theorem score (m n : ℤ) :
    (m-1)^2 + (n+1)^2 - (m^2+n^2) = 2*(1-(m-n)) := by ring

theorem neutral_move (m n : ℤ) :
    (m-1)^2 + (n+1)^2 = m^2+n^2 ↔ m-n = 1 := by
  have h := score m n
  omega

/-- In the order of the two addressed alternatives the reciprocal unitary
has entries a on the diagonal, b off diagonal. Remove its even phase to
give a+b=1. Write a=x+iy. The two squared moduli fix both real parts and
the two choices of imaginary sign. Two visits have entries 0 and 1. -/
theorem two_visits (x y : ℝ)
    (stay : x^2+y^2 = 1/2) (move : (1-x)^2+y^2 = 1/2) :
    x = 1/2 ∧ (y = 1/2 ∨ y = -(1/2)) ∧
    x^2-y^2 + (1-x)^2-y^2 = 0 ∧ 2*x*y - 2*(1-x)*y = 0 ∧
    2*(x*(1-x)+y^2) = 1 ∧ 2*(y*(1-x)-x*y) = 0 := by
  have hx : x = 1/2 := by linarith
  have hz : (y - 1/2)*(y - -(1/2)) = 0 := by rw [hx] at stay; linarith
  rcases mul_eq_zero.mp hz with h | h
  · have hy : y = 1/2 := by linarith
    exact ⟨hx, Or.inl hy, by rw [hx,hy]; ring, by rw [hx,hy]; ring,
      by rw [hx,hy]; ring, by rw [hx,hy]; ring⟩
  · have hy : y = -(1/2) := by linarith
    exact ⟨hx, Or.inr hy, by rw [hx,hy]; ring, by rw [hx,hy]; ring,
      by rw [hx,hy]; ring, by rw [hx,hy]; ring⟩

/-- Keeping a charged one-load move beside a vacancy at the old absolute
electric price is impossible on an integer link for either odd charge. -/
theorem paid (f q : ℤ) (hq : q = 1 ∨ q = -3) :
    (f-q)^2 ≠ f^2 := by
  intro hp
  rcases hq with h | h
  · have h' : 2*f = 1 := by rw [h] at hp; linarith
    omega
  · have h' : 2*f = -3 := by rw [h] at hp; linarith
    omega

assert_no_sorry score
assert_no_sorry neutral_move
assert_no_sorry two_visits
assert_no_sorry paid
end ReciprocalSeamV4.Ties
