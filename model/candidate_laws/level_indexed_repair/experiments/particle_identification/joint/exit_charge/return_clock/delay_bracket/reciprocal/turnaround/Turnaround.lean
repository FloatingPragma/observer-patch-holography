import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace OPH.Turnaround

/-- Direct forward and return legs flank service at the responder. Two
marks from one independent watch are causally enclosed by that service. -/
theorem transit_upper {start receipt mark₁ mark₂ issue finish : ℝ}
    (openMark : receipt ≤ mark₁) (closeMark : mark₂ ≤ issue) :
    (receipt - start) + (finish - issue) ≤ (finish - start) - (mark₂ - mark₁) := by
  linarith

/-- With independent upper bounds on remaining service, two disjoint
intervals for total propagation rule out one held propagation time. -/
theorem held_test {trip₁ trip₂ watch₁ watch₂ overhead₁ transit : ℝ}
    (first : trip₁ - watch₁ - overhead₁ ≤ transit) (second : transit ≤ trip₂ - watch₂)
    (disjoint : trip₂ - watch₂ < trip₁ - watch₁ - overhead₁) : False := by
  linarith

end OPH.Turnaround
