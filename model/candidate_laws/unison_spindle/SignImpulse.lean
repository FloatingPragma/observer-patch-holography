import Std

/-! Algebra for the impulse and sign measurement. The pointer hypotheses
and the trace over the oscillator are stated in the accompanying argument. -/
namespace Spindle.Kick

/-- Cancel the interference term in the real part of the signed product.
a+ib and c+id are the two rotated block amplitudes. -/
theorem signed {K : Type} [Lean.Grind.CommRing K] (a b c d : K) :
    (a+c)*(a-c)+(b+d)*(b-d) = (a^2+b^2)-(c^2+d^2) := by grind

/-- Projection removes any scalar gain of the measured current.
Here h is the raw projection of the path, n the squared length of
that current and r the coefficient removed from the path. -/
theorem remove {K : Type} [Lean.Grind.CommRing K]
    (x y b h n r : K) (proj : r*n=h) : (x+b*h)-r*(y+b*n) = x-r*y := by grind

/-- For a projector the unmeasured orthogonal residual has squared
length p minus p squared minus the squared difference. -/
theorem residual {K : Type} [Lean.Grind.CommRing K] (p g : K) :
    p-2*p*p-2*g*g+p*p+g*g = p*(1-p)-g^2 := by grind

/-- The gap to the optimal squared response at fixed native variance,
for any pair of components after whitening. -/
theorem response {K : Type} [Lean.Grind.CommRing K] (a b x y : K) :
    (a*a+b*b)*(x*x+y*y)-(a*x+b*y)^2 = (a*y-b*x)^2 := by grind

/-- Even twelve million independent repeats leave the stated bound
below one native standard deviation. -/
theorem replication : 12000000 * 288^2 < 1000000^2 := by decide

end Spindle.Kick
