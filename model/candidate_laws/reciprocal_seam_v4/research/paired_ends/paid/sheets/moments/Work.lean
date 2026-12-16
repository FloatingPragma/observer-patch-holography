import Init

/-!
Scalar implications of the work comparison. The path expansion,
the occupied reference and the matching factorization are separate inputs.
-/
namespace ReciprocalSeam.Sheets.Work
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Diagonal work cancels in the signed arm average. -/
theorem contrast (a b c : F) :
    (a+b+2*c)-(a+b-2*c) = 4*c := by grind

/-- After taking expectations the linear term vanishes. -/
theorem thirdLink (a b c f : F) :
    (a+f)*(b+f)*(c+f) = a*b*c+(a*b+b*c+a*c)*f+(a+b+c)*f^2+f^3 := by grind

/-- Compute the no-transfer debit using both signed energy sums. -/
theorem neutral (a b x y : F) (total : a+b = 1) :
    2*(b*x+a*y) = (x+y)-(a-b)*(x-y) := by grind

/-- The order-four moment minor in central and raw coordinates. -/
theorem gram (a b c d : F) :
    (b-a^2)*(d-b^2)-(c-a*b)^2 =
    (b-a^2)*(d-4*a*c+6*a^2*b-3*a^4)-(b-a^2)^3-(c-3*a*b+2*a^3)^2 := by grind

/-- With two prices, the quadratic column is in the first two columns' span. -/
theorem twoPrices (a b c d s p : F)
    (h2 : b = s*a-p) (h3 : c = s*b-p*a) (h4 : d = s*c-p*b) :
    (b-a^2)*(d-b^2)-(c-a*b)^2 = 0 := by grind

/-- Add one independent centred swap of variance q to n previous swaps.
The extra contribution r is the square of the swap's diagonal difference. -/
theorem fourthStep (n q w r t : F)
    (hyp : t = (3*n^2-2*n)*q^2+q*w) :
    t+6*n*q^2+q^2+q*r =
    (3*(n+1)^2-2*(n+1))*q^2+q*(w+r) := by grind

end ReciprocalSeam.Sheets.Work
