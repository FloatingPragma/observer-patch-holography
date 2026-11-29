import Mathlib.Tactic

namespace OPH.MamenasVisser.WeighedReturn

/-- The real deposited polarization gives equal weights to the conjugate
circular modes. In a triplet with levels offset-g, offset, offset+g the
mean is offset. Different physical references give different excesses. -/
theorem rawRestReferences (pos axial neg g offset : ℝ)
    (total : pos + axial + neg = 1) (conjugate : pos = neg) :
    let m := pos * (offset+g) + axial * offset + neg * (offset-g)
    m = offset ∧ m - offset = 0 ∧ m - (offset-g) = g := by
  dsimp
  have hm : pos * (offset+g) + axial * offset + neg * (offset-g) = offset := by
    calc
      _ = (pos+axial+neg)*offset + (pos-neg)*g := by ring
      _ = offset := by rw [total, conjugate]; ring
  exact ⟨hm, by rw [hm]; ring, by rw [hm]; ring⟩

/-- A charged terminal sector and a neutral initial site differ by exactly
one in the measured occupancy. A sector chemical potential then adds that
offset to balanced work, independently of the source's angular motion. -/
theorem sectorCreationWork (source blank debit offset : ℝ)
    (balanced : source - blank = debit) :
    (source + offset * 1) - (blank + offset * 0) = debit + offset := by
  linarith

/-- A finite ready-to-loaded transfer can carry each coherent angular
component through the same battery shift. Summing the shifted site and
the reduced battery reproduces the same initial total on every branch. -/
theorem batteryTransfer (intrinsic battery offset : ℝ) :
    (intrinsic + offset) + (battery - offset) = intrinsic + battery := by ring

/-- A decoder of identical terminal records cannot return two distinct
balanced work readings. Equalities are exact, without a mass-shell premise. -/
theorem workNotIdentified {α : Type*} (read : α → ℝ) (r₁ r₂ : α)
    (same : r₁ = r₂) (w d : ℝ) (nonzero : d ≠ 0) :
    ¬ (read r₁ = w ∧ read r₂ = w+d) := by
  rintro ⟨h, h'⟩
  rw [same] at h
  exact nonzero (by linarith)

end OPH.MamenasVisser.WeighedReturn
