import Mathlib.Data.Real.Basic
import Mathlib.Util.AssertNoSorry
import Mathlib.LinearAlgebra.CrossProduct
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
A conditional implication for an identification of the material current with
a normalized weak response. No hypothesis about the seam is supplied here.
Use the commutator in the Pauli basis σᵢ/2, divided by i.
-/
namespace ReciprocalSeam.PortResponse

open Matrix

abbrev Axis := Fin 3 → ℝ

/-- A transverse comparison survives and the first two cyclic brackets
agree. No value of the length of x is assumed. -/
theorem axial_length (x y z : Axis) (alive : y ≠ 0)
    (xy : x ⨯₃ y = z) (zx : z ⨯₃ x = y) : x ⬝ᵥ x = 1 := by
  have orth : y ⬝ᵥ x = 0 := by
    rw [dotProduct_comm, ← zx, dot_cross_self]
  have h := cross_cross_eq_smul_sub_smul x y x
  rw [xy, zx, orth, zero_smul, sub_zero] at h
  have van : (x ⬝ᵥ x - 1) • y = 0 := by
    rw [sub_smul, one_smul, ← h, sub_self]
  exact sub_eq_zero.mp ((smul_eq_zero.mp van).resolve_right alive)

/-- For a Hermitian weak generator -(d I + x·σ)/2, the two eigenvalues
    have this trace and determinant. d is the unwrapped parent response
    per material generator in the commutator units. -/
theorem split (x y z : Axis) (alive : y ≠ 0)
    (xy : x ⨯₃ y = z) (zx : z ⨯₃ x = y)
    (d u v : ℝ) (tr : u + v = -d)
    (det : 4 * (u * v) = d^2 - x ⬝ᵥ x) :
    (u - v)^2 = 1 ∧
    ((u = 0 ∨ v = 0) ↔ d^2 = 1) ∧
    (d = 1 → (u = 0 ∧ v = -1) ∨ (v = 0 ∧ u = -1)) := by
  rw [axial_length x y z alive xy zx] at det
  have gap : (u - v)^2 = 1 := by
    have h : (u + v)^2 = d^2 := by rw [tr, neg_sq]
    nlinarith
  have kernel : (u = 0 ∨ v = 0) ↔ d^2 = 1 := by
    rw [← mul_eq_zero]
    constructor <;> intro h <;> linarith
  refine ⟨gap, kernel, ?_⟩
  intro unit
  rcases kernel.mpr (by rw [unit, one_pow]) with hu | hv
  · exact Or.inl ⟨hu, by linarith⟩
  · exact Or.inr ⟨hv, by linarith⟩

/-- A residual overlap can weaken the sign contrast. Even with different
    strengths the same-axis error rates obey a common linear inequality. -/
theorem error_bound (x y z c loss : ℝ) (norm : x^2 + y^2 + z^2 = 1)
    (cap : z^2 ≤ c) (pos : 0 ≤ loss) :
    (1 - c) * (loss * (1 - x^2) + loss * (1 - y^2)) ≤
    (1 + c) * (loss * (1 - z^2)) := by
  have h : 1 - x^2 + (1 - y^2) = 1 + z^2 := by linarith
  rw [← mul_add, h]
  nlinarith [mul_le_mul_of_nonneg_left cap pos]

assert_no_sorry axial_length
assert_no_sorry split
assert_no_sorry error_bound

end ReciprocalSeam.PortResponse
