import Std

/-! Local identities for the reciprocal impulse calculations.
The detector law, independence and Fourier estimates are analytic assumptions
and arguments in IMPULSE_NOISE.md and HAND_ROUTES.md. -/
namespace Spindle.Impulse

variable {K : Type} [Lean.Grind.CommRing K]

/-- Every crossed link carries the two opposite orientations.
The centred block values, in twelfths, are +5 and -5. -/
theorem center (a b : K) :
    (4*a-6*b) - (5*a-5*b) = -(a+b) := by grind

/-- Average two reports with equal variance. Twice the excess noise
factor, compared with using equal weights, is a square. -/
theorem average (w : K) :
    2*(w^2+(1-w)^2)-1 = (2*w-1)^2 := by grind

/-- Two consecutive reported momenta, with meter errors u,v.
The same drive g is in the force and the loop measurement. -/
theorem difference (p j h g u v n b : K) :
    ((p+j-h*g+b)+v) - (p+u) + h*(g+n) - j = v-u+h*n+b := by grind

/-- A fair independent sign with amplitude a contributes -2a^4
to the fourth cumulant of a centred remainder with moments s,t. -/
theorem cumulant (s t a : K) :
    (t+6*s*a^2+a^4)-3*(s+a^2)^2 = t-3*s^2-2*a^4 := by grind

/-- In a whitened direction w=d/(1+d), r scales the trial variance.
This gives the squared inverse normalizer in the Gaussian integral. -/
theorem allowance (w d r : K) (h : w*(1+d)=d) :
    (1-w)*(1+w*(1+r*d)) = 1+(r-1)*w^2 := by grind

/-- A row that vanishes on a path also vanishes on the final
unknown link once the contribution from its other links is zero. -/
theorem isolate (x other : K) (zero : other=0)
    (through : other+x=0 ∨ other-x=0) : x=0 := by grind

end Spindle.Impulse
