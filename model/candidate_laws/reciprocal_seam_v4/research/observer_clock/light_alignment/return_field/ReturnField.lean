import Init

/-!
Scalar identities for the reference voltage, heat comparison and marked release.
The operator bounds and charge preparation hypotheses are in the package text.
-/
namespace ReciprocalSeam.Guide.ReturnField
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- A common change of parked partner adds the same flow to each
column and its mean. Cancel that shift component by component. -/
theorem cancelPark (x mean shift : F) :
    (x+shift)^2 + (mean+shift)^2 - 2*(x+shift)*(mean+shift) =
    (x-mean)^2 := by grind

/-- Subtracting half the mean pair price recovers the squared
distance to the average flow. Here s is the second moment. -/
theorem wholePairs (x mean s : F) :
    (x^2-2*x*mean+s)-(s-mean^2) = (x-mean)^2 := by grind

/-- The diagonal shift turns the scalar heat majorant into a
polynomial with positive coefficients. -/
theorem polynomial (x : F) :
    64-8*x+x^2 = 49+2*(3-x)+(3-x)^2 := by grind

/-- If a trial has unit norm, the squared overlap with its unnormalized
accepted component is the square of the acceptance probability. Here q
is the failed weight and z the rejected component's overlap. -/
theorem marked (p q z : F) (unit : p+q = 1) (rejected : z = q) :
    (1-z)^2 = p^2 := by grind

end

/-- Disjoint bounds on two differences rule out a common excess. -/
theorem distinct (charged₁ charged₂ control₁ control₂ l u : Int)
    (first : charged₁-control₁ ≤ u) (second : l ≤ charged₂-control₂)
    (gap : u < l) : charged₁-control₁ ≠ charged₂-control₂ := by omega

end ReciprocalSeam.Guide.ReturnField
