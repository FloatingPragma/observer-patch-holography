import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! A single far receiver reads two branches of the same launched tag at the
same source. Its booked clock units and error bounds are inputs. -/
namespace OPH.ReciprocalSeam.LocalizedPaths

/-- Meeting both observational error bounds requires at least this much
separation between branch-specific arrivals. A common clock offset, or a
common additive flight delay, cancels even if its value is unknown. -/
theorem branch_separation {direct early shift directRead earlyRead error : ℝ}
    (hd : |direct + shift - directRead| ≤ error)
    (he : |early + shift - earlyRead| ≤ error) :
    directRead - earlyRead - 2 * error ≤ direct - early ∧
    direct - early ≤ directRead - earlyRead + 2 * error := by
  rw [abs_le] at hd he
  constructor <;> linarith

/-- The stated decimal bounds round outwards around the two far-hand
readings on the converting source. The interval excludes a single
arrival shared by both branches on this clock. -/
theorem tagged_contrast {direct early shift directRead earlyRead error : ℝ}
    (hd : |direct + shift - directRead| ≤ error)
    (he : |early + shift - earlyRead| ≤ error)
    (directLo : 4.0098 ≤ directRead) (earlyHi : earlyRead ≤ 3.0129)
    (precision : error ≤ 0.0609) : 0.875 < direct - early := by
  have lower := (branch_separation hd he).1
  linarith

assert_no_sorry branch_separation
assert_no_sorry tagged_contrast
end OPH.ReciprocalSeam.LocalizedPaths
