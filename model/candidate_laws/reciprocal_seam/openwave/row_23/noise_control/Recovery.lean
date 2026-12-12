import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-! Recovery on a known cycle space. The factorization of the two losses
from the Gaussian shift law and the phase transducer are separate premises. -/
namespace ReciprocalSeam.OW23.Noise

/-- Per line, an arbitrary time-independent multiplier drops out. -/
theorem second (a c : ℝ) :
    a * (1 - (2*c^2 - 1)) = 2 * (1+c) * (a * (1-c)) := by ring

variable {n : Type} [Fintype n] [DecidableEq n]

/-- Reconstruct the cycle-space matrix from its block on independent
projected transfers. Here R is the projection map for these contacts. -/
theorem liftBlock (R S X : Matrix n n ℝ) (left : S * R = 1) :
    S * (R * X * R.transpose) * S.transpose = X := by
  have h : R.transpose * S.transpose = 1 := by
    rw [← Matrix.transpose_mul, left, Matrix.transpose_one]
  rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, left, Matrix.one_mul, Matrix.mul_assoc,
      h, Matrix.mul_one]

/-- Y is the second loss and X the first. Recover twice the cosine plus
twice the identity, even with degeneracies and unknown noise strengths. -/
theorem recover (X Y L B : Matrix n n ℝ) (full : L * X = 1)
    (relation : Y = X * B) : L * Y = B := by
  rw [relation, ← Matrix.mul_assoc, full, Matrix.one_mul]

/-- A common transfer phase offset cancels on each arm, allowing independent
noise and offsets on the second preparation. -/
theorem gain (y y' v v' a b g : ℝ) (h : y = a + g*v) (h' : y' = b + g*v') :
    (y-a)*v' = (y'-b)*v := by rw [h,h']; ring

end ReciprocalSeam.OW23.Noise
