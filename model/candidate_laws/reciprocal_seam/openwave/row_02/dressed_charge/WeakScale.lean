import Lean

/-!
The observation model has three positions, two nearest exchanges, and one
common phase adjustment. The velocity is odd under opposite additional
pushes after differencing. The work is averaged over those pushes.
-/

namespace ReciprocalSeam.WeakScale
open Lean.Grind OrderedRing

variable {F : Type} [CommRing F]

/-- Recover the inverse curvature without choosing a momentum observable. -/
theorem inverse (a s c v w : F) (circle : c*c+s*s=1)
    (speed : v=a*s) (work : w=a*(1-c)) :
    v*v+w*w = 2*a*w := by
  rw [speed, work]
  have h : a*a*(c*c+s*s)=a*a := by rw [circle]; grind
  grind

/-- Two inputs to the relay. Write the central amplitudes as a+ib and
e+if and the sums of outer amplitudes as c+id and g+ih. Here x and y
are diagonal responses, r and t twice the real and imaginary parts of
the off-diagonal entry. -/
theorem determinant (a b c d e f g h x y r t : F)
    (first : x=a*c+b*d) (second : y=e*g+f*h)
    (real : r=a*g+b*h+c*e+d*f)
    (imag : t=a*h-b*g+c*f-d*e) :
    4*x*y-r*r-t*t =
      -((a*g-b*h-c*e+d*f)^2+(a*h+b*g-c*f-d*e)^2) := by
  rw [first, second, real, imag]
  grind

variable [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

/-- A positive definite response on both directions would have a positive
determinant. The identity above supplies its two real squares. -/
theorem excludes_positive (x y r t p q : F)
    (det : 4*x*y-r*r-t*t = -(p^2+q^2)) :
    4*x*y ≤ r*r+t*t := by
  have square (z : F) : 0 ≤ z*z := by
    rcases (Std.le_total : 0 ≤ z ∨ z ≤ 0) with h | h
    · exact mul_nonneg h h
    · have h' : 0 ≤ -z := by grind
      have := mul_nonneg h' h'
      grind
  have hp := square p
  have hq := square q
  grind

end ReciprocalSeam.WeakScale
