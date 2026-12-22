import Mathlib

namespace OPH.MamenasVisser.ColdOpticalCarrierPhase

/-- Repeating the same retained positive projector before resolving the
cold locations has exactly the same action as its first application. -/
theorem extra_positive_offers {R : Type*} [Monoid R] (P : R)
    (rebook : P * P = P) (n : ℕ) : P ^ (n + 1) = P := by
  induction n with
  | zero => simp
  | succ n ih => rw [pow_succ, ih, rebook]

/-- Real attenuation of the occupied branch scales the full Ramsey
interference, including both quadratures, by the same real factor. -/
theorem carrier_interference (ground occupied : ℂ) (loss : ℝ) :
    (starRingEnd ℂ) ground * ((loss : ℂ) * occupied) =
      (loss : ℂ) * ((starRingEnd ℂ) ground * occupied) := by ring

/-- Opposite occupied rays give the same probability at every linear
polarization analyzer. -/
theorem opposite_rays_same_read (overlap : ℂ) :
    Complex.normSq (-overlap) = Complex.normSq overlap := by simp

end OPH.MamenasVisser.ColdOpticalCarrierPhase
