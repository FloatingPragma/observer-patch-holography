import Mathlib

namespace OPH.MamenasVisser.OrbitClock

/-- Vectorizing a real orthogonal turn on two local copies fixes the
identity and preserves the trace of every mark. -/
theorem twin_blank_and_trace {ι : Type*} [Fintype ι] [DecidableEq ι]
    (R T : Matrix ι ι ℂ) (left : R * R.transpose = 1) (right : R.transpose * R = 1) :
    R * (1 : Matrix ι ι ℂ) * R.transpose = 1 ∧
    Matrix.trace (R * T * R.transpose) = Matrix.trace T := by
  constructor
  · simpa using left
  · calc
      Matrix.trace (R * T * R.transpose) = Matrix.trace (R.transpose * (R * T)) :=
        Matrix.trace_mul_comm _ _
      _ = Matrix.trace T := by rw [← Matrix.mul_assoc, right, Matrix.one_mul]

/-- A time Fourier analyzer may give arbitrary complex amplitudes at each
wait. Once two marks have orthogonal addresses the bin law adds their
intensities, making the sign of either spatial arm invisible. -/
theorem clock_sign {ι : Type*} [Fintype ι] (w a b : ι → ℂ) :
    Complex.normSq (∑ k, w k * a k) + Complex.normSq (∑ k, w k * -b k) =
    Complex.normSq (∑ k, w k * a k) + Complex.normSq (∑ k, w k * b k) := by
  simp [Finset.sum_neg_distrib]

end OPH.MamenasVisser.OrbitClock

