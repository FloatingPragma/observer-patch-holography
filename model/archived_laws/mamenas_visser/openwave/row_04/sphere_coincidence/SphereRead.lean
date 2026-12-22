import Mathlib.Tactic.NoncommRing
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.SphereRead

/-- A nondistinguishing comparison cannot mix the commuting total-number bins.
Here p is either sharp swap sign, q is a sharp optical count and x the input. -/
theorem commuting_postselection {R : Type*} [Ring R] (p q x : R) (comm : p*q = q*p) :
    q*(p*x*p)*q = p*(q*x*q)*p := by
  calc
    q * (p*x*p) * q = (q*p)*x*(p*q) := by noncomm_ring
    _ = (p*q)*x*(q*p) := by rw [comm]
    _ = p*(q*x*q)*p := by noncomm_ring

/-- A reference with one mark removes one common count from both compared totals. -/
theorem remove_reference (incoming returned : ℕ) (h : incoming + 1 = returned + 1) :
    incoming = returned := Nat.add_right_cancel h

/-- The SWAP-minus mean directly gives the return overlap on two sharp like-sector preparations. -/
theorem overlap_from_joint (q overlap acceptance joint : ℝ)
    (parity : 2*q=1-overlap) (coincidence : joint=acceptance*q) :
    2*joint=acceptance*(1-overlap) := by
  rw [coincidence, ← parity]
  ring

end OPH.MamenasVisser.SphereRead
