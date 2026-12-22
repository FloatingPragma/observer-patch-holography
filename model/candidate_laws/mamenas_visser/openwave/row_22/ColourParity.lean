import Mathlib

namespace OPH.MamenasVisser.ColourParity

/-- In a local test/reference pair the coefficient array transforms by U X Uᵀ.
Exchanging the two registers transposes this array, including for complex U. -/
theorem swap_same_turn {n : Type*} [Fintype n] (U X : Matrix n n ℂ) :
    (U * X * U.transpose).transpose = U * X.transpose * U.transpose := by
  simp only [Matrix.transpose_mul, Matrix.transpose_transpose, Matrix.mul_assoc]

/-- For the joint two-sign effect F and a co-rotation W, the Heisenberg
effect is unchanged. K is the adjoint of W on the occupied sector. -/
theorem preserved_effect {M : Type*} [Monoid M] (K F W : M)
    (unitary : K * W = 1) (matched : F * W = W * F) : K * F * W = F := by
  calc
    K * F * W = K * (F * W) := mul_assoc _ _ _
    _ = K * (W * F) := by rw [matched]
    _ = (K * W) * F := (mul_assoc _ _ _).symm
    _ = F := by rw [unitary, one_mul]

end OPH.MamenasVisser.ColourParity
