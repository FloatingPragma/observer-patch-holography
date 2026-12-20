import Std

/-! Algebra of two linear questions of the corrected doublet.
The Gaussian identification of the unique response is in the derivation. -/

namespace Spindle.Rim
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Orthogonal noise directions imply the two variances obey this identity. -/
theorem noise (c b : F) (cancel : c*b = -1) :
    (3*(1+c*c)-3)*(3*(1+b*b)-3) = 9 := by
  have h := congrArg (fun x => x*x) cancel
  grind

/-- Two independent readings recombine to the squared magnitude. -/
theorem total (x y r : F) (root : r*r = 2) :
    (2*x+r*y)^2+2*(x-r*y)^2 = 6*(x^2+y^2) := by
  have h := congrArg (fun z => z*(y*y)) root
  grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- If the exponential reader has peak at most one, the variance
of the other unbiased Gaussian input is at least nine. -/
theorem precision (d v : F) (product : (d-3)*(v-3) = 9)
    (peak : 6 ≤ 4*(6-d)) (extra : 3 ≤ v) : 9 ≤ v := by
  have h := OrderedRing.mul_nonneg (show 0 ≤ 9-2*d by grind) (show 0 ≤ v-3 by grind)
  grind

/-- Converting a difference of two readings with independent error bounds. -/
theorem balance (measuredK measuredA targetK targetA eK eA : F)
    (klo : targetK-eK ≤ measuredK) (khi : measuredK ≤ targetK+eK)
    (alo : targetA-eA ≤ measuredA) (ahi : measuredA ≤ targetA+eA) :
    measuredK-measuredA-(eK+eA) ≤ targetK-targetA ∧
    targetK-targetA ≤ measuredK-measuredA+(eK+eA) := by grind

end Spindle.Rim
