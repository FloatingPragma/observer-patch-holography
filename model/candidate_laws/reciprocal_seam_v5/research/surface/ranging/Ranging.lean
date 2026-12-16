import Init

/-!
Scalar steps in the gain inversion, dimension and pivot certificates.
The receiver and finite matrix arguments are given in the experiment.
-/

namespace ReciprocalSeam.Ranging
open Lean.Grind

variable {F : Type} [CommRing F]

-- Ax and Ay are squared norms. The dot product is c. Clear denominators
-- after mapping x to x/Ax and y to y/Ay.
theorem invert (Ax Ay c : F) :
    Ay^2*Ax + Ax^2*Ay - 2*Ay*Ax*c = Ax*Ay*(Ax+Ay-2*c) := by grind

-- Off-diagonal readings D_ij = b_i b_j r_ij². Cancelling end gains at pivot p.
theorem gains (a b p ij ip jp : F) :
    (a*b*ij)*p^2*ip*jp = (a*p*ip)*(b*p*jp)*ij := by grind

-- After scaling the pivot row to ones, write the vector on the other
-- receivers as s times an anchor plus a zero-sum vector. The anchor
-- diagonal is zero. Its cross term with the vector is k.
theorem split (pivot s k z : F) :
    2*pivot*s + 2*s*k + z = 2*(pivot+k)*s + z := by grind

-- Increment of the squared-range quadratic form when a point of weight
-- a is added. Existing moments are total weight, first moment and second moment.
theorem moment (a x total first second : F) :
    2*(total+a)*(second+a*x^2)-2*(first+a*x)^2 =
    (2*total*second-2*first^2) + 2*a*(total*x^2-2*x*first+second) := by grind

-- Each branch below the fork contributes half the drop in height.
def dropSum : F → List F → F
  | start, [] => start
  | start, x :: tail => start-x+dropSum x tail

theorem telescope (start : F) (tail : List F) :
    dropSum start tail = start := by
  induction tail generalizing start with
  | nil => rfl
  | cons x xs ih =>
    rw [dropSum, ih]
    grind

-- Eliminate a strictly positive pivot, after multiplication by that pivot.
theorem eliminate (a x b y c : F) :
    a*(a*x^2 + 2*b*x*y + c*y^2) =
    (a*x + b*y)^2 + (a*c-b^2)*y^2 := by grind

end ReciprocalSeam.Ranging
