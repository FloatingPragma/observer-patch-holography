import Mathlib.Data.ZMod.Basic

/-! Integer material records at the ends of a booked transfer determine the
same change of colour-centre class as the recorded charge increments. This
uses the integer material receipts independently of rational electric face
readings. It does not assign a colour phase to a field seam. -/

namespace ReciprocalSeam.CustodyCurrent

structure MaterialReading where
  colourCount : ℤ
  wholeUnits : ℤ
  chargeThirds : ℤ
  calibrated : chargeThirds = colourCount + 3 * wholeUnits

def chargeIncrement (before after : MaterialReading) : ℤ :=
  after.chargeThirds - before.chargeThirds

def colourIncrement (before after : MaterialReading) : ℤ :=
  after.colourCount - before.colourCount

/-- The signed charge change and colour-count change have the same class.
The units in the charge record are thirds of the elementary charge. -/
theorem increment_class (before after : MaterialReading) :
    (chargeIncrement before after : ZMod 3) = (colourIncrement before after : ZMod 3) := by
  have three_zero : (3 : ZMod 3) = 0 := by decide
  simp [chargeIncrement, colourIncrement, before.calibrated, after.calibrated, three_zero]

/-- Add the signed increments of any finite collection of material receipts.
Each pair is ordered from the before reading to the after reading. -/
theorem receipt_sum_class (receipts : List (MaterialReading × MaterialReading)) :
    ((receipts.map (fun r => chargeIncrement r.1 r.2)).sum : ZMod 3) =
      ((receipts.map (fun r => colourIncrement r.1 r.2)).sum : ZMod 3) := by
  induction receipts with
  | nil => simp
  | cons receipt remaining ih =>
    simp only [List.map_cons, List.sum_cons, Int.cast_add, increment_class, ih]

end ReciprocalSeam.CustodyCurrent
