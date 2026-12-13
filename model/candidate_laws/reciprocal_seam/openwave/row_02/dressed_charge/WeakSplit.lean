import Lean

/-!
Two measured local work increments and the total price of the first delivery.
Prices refer to stationary comparisons in a common unit. A known field term
is subtracted before assigning a local price. Neither endpoint has been
assumed to have a nonnegative addition or removal price.
-/
namespace ReciprocalSeam.WeakSplit
open Lean.Grind

variable {F : Type} [CommRing F]

structure Account (F : Type) where
  loadedR : F
  loadedJ : F
  angularR : F
  angularJ : F

def readings (a : Account F) : F × F × F :=
  (a.loadedR + a.loadedJ, a.angularR - a.loadedR, a.angularJ - a.loadedJ)

def shift (a : Account F) (z : F) : Account F :=
  ⟨a.loadedR + z, a.loadedJ - z, a.angularR + z, a.angularJ - z⟩

/-- The measured local increments remove any independent local baseline,
and the joint delivery removes all but one degree of freedom. -/
theorem same_iff (a b : Account F) :
    readings a = readings b ↔ ∃ z, b = shift a z := by
  constructor
  · intro h
    simp [readings] at h
    refine ⟨b.loadedR - a.loadedR, ?_⟩
    cases a
    cases b
    simp [shift] at *
    grind
  · rintro ⟨z, rfl⟩
    simp [readings, shift]
    grind

/-- A direct joint survey is an independent consistency check on this
additive endpoint account. Its value cannot determine the missing offset. -/
theorem joint (a : Account F) (total r j : F)
    (h : readings a = (total, r, j)) :
    a.angularR + a.angularJ = total + r + j := by
  simp [readings] at h
  grind

/-- At fixed load and signed charge the exchange probe sees neither
choice of origin, including when both are changed together. -/
theorem local_work (b k n q priceLoad priceCharge : F) :
    (k + n*priceLoad + q*priceCharge) -
      (b + n*priceLoad + q*priceCharge) = k - b := by grind

/-- Only under an additional individual price comparison would equality
of increments suffice for equality of the two assigned prices. -/
theorem equal (a : Account F) (total k : F)
    (h : readings a = (total, k, k)) :
    a.angularR = a.angularJ ↔ a.loadedR = a.loadedJ := by
  simp [readings] at h
  grind

end ReciprocalSeam.WeakSplit
