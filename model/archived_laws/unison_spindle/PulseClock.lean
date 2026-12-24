import Std

/-! Algebra for the proposed Spindle pulse comparison.
The canonical coupling, response, sample and timing conditions enter separately. -/

namespace Spindle.Pulses

/-- Eliminate both initial conditions from the free two-step recurrence.
An imperfect middle coefficient leaves a linear displacement. -/
theorem residual {K : Type} [Lean.Grind.CommRing K] (x y z c g d : K)
    (step : z = 2*c*y-x+d) :
    x-2*g*y+z = d+2*(c-g)*y := by grind

/-- The three commutators in chronological order, in units of the
one-step commutator. Both orientations have the same quadratic term. -/
theorem phase {K : Type} [Lean.Grind.CommRing K] (c g s : K) :
    s*(-2*g*s)+2*c*s*s+(-2*g*s)*s = -2*(2*g-c)*s^2 := by grind

/-- The three arm amplitudes before taking the imaginary part.
Stars are named independently so the identity applies in a commutative
ring. On complex amplitudes they denote conjugation. -/
theorem arms {K : Type} [Lean.Grind.CommRing K] (a b z w r : K) :
    (a*r*z)*(a*r*w)*b^2 = (a*b)^2*(z*w)*r^2 := by grind

/-- The difference between linear interpolation and the reciprocal
at a convex combination, with the three positive denominators cleared. -/
theorem envelope {K : Type} [Lean.Grind.CommRing K] (a b t : K) :
    (t*b+(1-t)*a)*(t*a+(1-t)*b)-a*b = t*(1-t)*(a-b)^2 := by grind

/-- Margins for the two predictions and the example joint disturbance.
The first two inequalities use thousandths of the sign statistic. -/
theorem margins :
    70+175 < 320 ∧ 320+175 < 559 ∧
    11362+1044*10^17 < 105*10^18 := by decide

end Spindle.Pulses
