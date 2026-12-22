import Mathlib

namespace RetainedBoundaryDelay

/-- A literal exchange preserves the sum of two separately read local
energies on every pair of identical physical specimens exactly when the two
readers differ by one additive offset. Equal level spacing alone is weaker. -/
theorem exchange_preserves_iff_offset {Specimen : Type*} (reference : Specimen)
    (source receiver : Specimen → ℚ) :
    (∀ a b, source a + receiver b = source b + receiver a) ↔
      (∃ c, ∀ a, source a - receiver a = c) := by
  constructor
  · intro same
    refine ⟨source reference - receiver reference, ?_⟩
    intro a
    have h := same a reference
    linarith
  · rintro ⟨c, same⟩ a b
    have ha := same a
    have hb := same b
    linarith

/-- Discarding the diagnostic sign produces an equal mixture of direct and
exchanged amplitudes in each real quadrature. -/
theorem unread_sign (direct exchanged : ℚ) :
    ((direct + exchanged) / 2)^2 + ((direct - exchanged) / 2)^2 =
    (direct^2 + exchanged^2) / 2 := by
  ring

/-- After a local turn, subtracting reserve work reconstructs the pre-turn
material on that same retained outcome. -/
theorem remove_local_payment (line after beforeReserve afterReserve : ℤ)
    (balance : after + afterReserve = line + beforeReserve) :
    after - (beforeReserve - afterReserve) = line := by
  omega

/-- A held schedule can delay the completion of a retained route without
changing its independent posted-word history. -/
theorem shifted_aperture (tick wait hops : ℕ) (positive : 0 < hops) :
    hops ≤ tick - wait ↔ wait + hops ≤ tick := by
  omega

end RetainedBoundaryDelay
