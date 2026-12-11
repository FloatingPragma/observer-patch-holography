import Std

namespace ReciprocalSeam.ClosedComponents

/-- Use a common denominator for rational readings at the two electrodes.
A closed absolute source made only of the recorded stocks cannot balance
both of these enrolled components at a nonzero weak calibration. -/
theorem closed_sources {colour weak : Int}
    (level1 : 32 * colour = 26 * weak)
    (level2 : 124 * colour = 102 * weak) : weak = 0 ∧ colour = 0 := by
  omega

/-- Subtract the two primitive electric calibrations at the same facing meter.
Only the change in colour custody remains. -/
theorem coupling_contrast (colour₁ colour₂ weak colours lower : Int) :
    (colour₁ * colours - weak * lower) - (colour₂ * colours - weak * lower) =
      (colour₁ - colour₂) * colours := by
  rw [Int.sub_mul]
  omega

/-- An aggregate of pulses in whole weak units is still a whole-unit pulse. -/
theorem integer_cut (pulses : List Int) :
    (pulses.map (fun k => 3 * k)).sum = 3 * pulses.sum := by
  induction pulses with
  | nil => decide
  | cons k tail ih => simp [ih, Int.mul_add]

/-- In a fixed-colour-number preparation a common colour offset cancels
from the difference between two branches of a spatially uniform probe.
A vacuum-to-determinant reference would compare different sectors. -/
theorem fixed_number_contrast (offset colourCount left right : Int) :
    (left + offset * colourCount) - (right + offset * colourCount) = left - right := by omega

/-- A separately established neutral three-colour, upper-weak, lower-weak
source would force the fraction. This premise is stronger than conservation. -/
theorem neutral_five_stock (colour weak : Int) (balance : 3 * colour + 0 - weak = 0) :
    3 * colour = weak := by omega

/-- The two minimal candidate cores differ by a single lower weak stock.
Their relative charge reads one weak unit for *every* colour coefficient. -/
theorem two_core_charge_difference (colour weak : Int) :
    (6 * colour - weak) - (6 * colour - 2 * weak) = weak := by omega

/-- An absolute neutral core prepared independently of the electric reader
would supply the missing premise at this same inventory. -/
theorem neutral_core_fixes_unit (colour weak : Int) (neutral : 6 * colour - 2 * weak = 0) :
    3 * colour = weak := by omega

end ReciprocalSeam.ClosedComponents
