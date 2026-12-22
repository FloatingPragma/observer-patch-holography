import Mathlib

namespace OPH.MamenasVisser.CollectivePartnerTag

open Matrix

/-- A common real orthogonal turn commutes with the trace and exchange readers.
The trace projector uses the fixed coefficient 1/3 on the marked triplet. -/
theorem shared_turn {n : Type*} [Fintype n] [DecidableEq n]
    (R X : Matrix n n ℝ) (leftInv : R.transpose * R = 1)
    (rightInv : R * R.transpose = 1) :
    trace (R * X * R.transpose) = trace X ∧
      (R * X * R.transpose).transpose = R * X.transpose * R.transpose ∧
      R * 1 * R.transpose = 1 := by
  refine ⟨?_, ?_, ?_⟩
  · rw [trace_mul_comm (R * X) R.transpose, ← Matrix.mul_assoc, leftInv, one_mul]
  · simp only [transpose_mul, transpose_transpose, Matrix.mul_assoc]
  · simpa only [mul_one] using rightInv

end OPH.MamenasVisser.CollectivePartnerTag
