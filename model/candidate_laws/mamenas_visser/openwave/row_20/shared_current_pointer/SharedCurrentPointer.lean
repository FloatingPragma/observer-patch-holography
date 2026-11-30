import Mathlib

namespace SharedCurrentPointer

open Complex Matrix

abbrev Plane := Matrix (Fin 2) (Fin 2) ℂ

def exchange : Plane := !![0, 1; 1, 0]

def rightEnergy (rung : ℂ) : Plane := !![0, 0; 0, rung]

/-- Products of the two local phase observables restricted to the ordered
one-occupation basis `|rung, 0⟩, |0, rung⟩`. -/
def readXY : Plane := !![0, -I; I, 0]

def readYX : Plane := !![0, I; -I, 0]

/-- The energy-weighted difference of joined local phase parities is the
signed boundary current on every admitted one-occupation energy plane. -/
theorem current_from_local_parities (rung : ℂ) :
    I • (rightEnergy rung * exchange - exchange * rightEnergy rung) =
      (rung / 2) • (readXY - readYX) := by
  ext u v
  fin_cases u <;> fin_cases v <;>
    simp [rightEnergy, exchange, readXY, readYX] <;>
    ring

def signedSum (pp pm mp mm : ℚ) : ℚ := pp - pm - mp + mm

/-- Each mixed pointer branch occurs with equal probability. Multiplying the
following material read by the pointer product preserves the signed current. -/
theorem joined_current_survives (rungMean : ℚ) :
    signedSum (-rungMean / 4) (rungMean / 4) (rungMean / 4) (-rungMean / 4) =
      -rungMean := by
  unfold signedSum
  ring

/-- Each separately recorded pointer outcome has both opponent orientations.
Ignoring either pointer bit cancels the resolved material current. -/
theorem either_pointer_alone_cancels (rungMean : ℚ) :
    (-rungMean / 4) + rungMean / 4 = 0 ∧
      rungMean / 4 + (-rungMean / 4) = 0 := by
  constructor <;> ring

end SharedCurrentPointer
