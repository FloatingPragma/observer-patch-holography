import Mathlib.Data.Matrix.Mul

namespace ReciprocalSeam.SeamField

/-- The measured charge budget and the electric seam update share the same
local current. A curl may redistribute individual readings, while its
sum against any region cannot change the charge budget. -/
theorem preserves_budget {V L F R : Type*} [Fintype L] [Fintype F] [Ring R]
    (D : Matrix V L R) (C : Matrix L F R)
    (E J : Matrix L Unit R) (b : Matrix F Unit R)
    (ρ : Matrix V Unit R)
    (closed : D * C = 0) (initial : D * E = ρ) :
    D * (E - J + C * b) = ρ - D * J := by
  rw [Matrix.mul_add, Matrix.mul_sub, ← Matrix.mul_assoc D C b,
    closed, Matrix.zero_mul, initial, add_zero]

end ReciprocalSeam.SeamField
