import Mathlib.Tactic

namespace OPH.FourLinkArea

/-- a,b are two sides of a Euclidean triangle. Each is surveyed by two
observed links, and h bounds each of the four proper separations. -/
theorem area_cap (A a b h : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (ha' : a ≤ 2*h) (hb' : b ≤ 2*h) (area : 2*A ≤ a*b) :
    A ≤ 2*h^2 := by
  have hh : 0 ≤ 2*h := ha.trans ha'
  have hp := mul_le_mul ha' hb' hb hh
  nlinarith

/-- At Einstein normalization the exceptional face has A ≥ 16 log(3)
in Planck areas under the stated entropy and fixed-volume premises. -/
theorem four_link_requirement (A a b h : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (ha' : a ≤ 2*h) (hb' : b ≤ 2*h) (area : 2*A ≤ a*b)
    (source : 16 * Real.log 3 ≤ A) : 8 * Real.log 3 ≤ h^2 := by
  linarith [area_cap A a b h ha hb ha' hb' area]

/-- Shifting both face events and the final source receipt together
preserves their internal gap and increases the enclosing gap by the shift. -/
theorem quiet_cut (sourceStart faceStart faceEnd sourceEnd w : ℝ)
    (before : sourceStart < faceStart) (tour : faceStart < faceEnd)
    (afterTour : faceEnd < sourceEnd) (nonneg : 0 ≤ w) :
    sourceStart < faceStart+w ∧ faceStart+w < faceEnd+w ∧ faceEnd+w < sourceEnd+w ∧
    (faceEnd+w)-(faceStart+w) = faceEnd-faceStart ∧
    (sourceEnd+w)-sourceStart = sourceEnd-sourceStart+w := by
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> ring

end OPH.FourLinkArea
