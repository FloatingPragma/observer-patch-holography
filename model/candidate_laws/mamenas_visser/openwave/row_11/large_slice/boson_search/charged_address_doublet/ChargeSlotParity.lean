import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace OPH.MamenasVisser.ChargeSlotParity

/-- After an exchange parity is recorded, an arbitrary terminal amplitude reads
the two opposite charge-slot preparations with equal probability for each sign.
The common projector normalization is absorbed into the reader amplitudes. -/
theorem same_read_after_parity (a b sign : ℂ) (outcome : sign = 1 ∨ sign = -1) :
    Complex.normSq (a + sign * b) = Complex.normSq (sign * a + b) := by
  rcases outcome with rfl | rfl
  · simp
  · rw [show (-1 : ℂ) * a + b = -(a + (-1 : ℂ) * b) by ring, Complex.normSq_neg]

end OPH.MamenasVisser.ChargeSlotParity
