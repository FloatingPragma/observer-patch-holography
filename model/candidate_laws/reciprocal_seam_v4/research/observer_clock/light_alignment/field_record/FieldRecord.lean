import Init

/-!
Scalar parts of the field and motion comparisons. The operator hypotheses,
frequency bounds, matrix residuals and numerical precision are separate.
-/
namespace ReciprocalSeam.Guide.FieldRecord
open Lean.Grind

section
variable {F : Type} [CommRing F]

/-- Divide by s > 0 to separate creation from the scalar contribution. -/
theorem splitCost (s x y : F) :
    s*(1+s)*x^2 + (s+1)*y^2 - s*(x+y)^2 = (s*x-y)^2 := by grind

/-- Count the extra occupation in the selected mode. -/
theorem creation (n k : F) :
    (n+1)*(n+k+1) = (n+1)^2 + (n+1)*k := by grind

/-- For a ≥ v > h > b the factored difference is nonnegative. -/
theorem odds (a v h b : F) :
    (a-h)^2*(v-b) - (v-h)^2*(a-b) =
    (a-v)*((a-h)*(v-b)+(v-h)*(h-b)) := by grind

/-- Loss of a sign operation on an eigenvector of the compressed flag. -/
theorem refusal (p : F) :
    1-(2*p-1)^2 = 4*p*(1-p) := by grind

/-- Use both lower endpoint bounds. Here r ≤ p and r ≤ 1-p. -/
theorem inside (p r : F) :
    p*(1-p)-r*(1-r) = (p-r)*(1-r-p) := by grind

/-- Interference isolated by inverting the upper group. -/
theorem erase (a b : F) :
    (a+b)^2+(a-b)^2 = 2*(a^2+b^2) := by grind

/-- A trace pairing with the reported velocity product has doubled cross terms. -/
theorem pairing (a b c d e f x y z : F) :
    x*(a*x+d*y+e*z)+y*(d*x+b*y+f*z)+z*(e*x+f*y+c*z) =
    a*x^2+b*y^2+c*z^2+2*(d*x*y+e*x*z+f*y*z) := by grind

end

/-- In millionths, a low-price charge cannot live in either flag alone. -/
theorem separation (v u h : Nat) (hv : 213800 ≤ v) (hu : 221940 ≤ u)
    (hh : h ≤ 213500) : h < v ∧ h < u := by omega

/-- Combine one part of the excited floor with three parts of the scalar one.
All energies are in millionths. -/
theorem combine (x n : Int) (hu : 222000 ≤ x) (hs : 147000 + n ≤ x) :
    3*(n-35000) ≤ 4*(x-192000) := by omega

end ReciprocalSeam.Guide.FieldRecord
