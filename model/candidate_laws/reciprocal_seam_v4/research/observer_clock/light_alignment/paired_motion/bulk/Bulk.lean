import Init

/-!
Scalar identities for the paired periodic comparison. The field solution,
observer inputs, angular functional calculus and empirical intervals
are specified in the package derivations.
-/
namespace ReciprocalSeam.Guide.Bulk
open Lean.Grind

/-- Two classes of double move allow unequal conductances. -/
theorem symmetric (m b d : Nat) :
    6*d = m + 2*b + d ↔ m + 2*b = 5*d := by omega

/-- With equally priced double paths the common spatial metric fixes a ratio. -/
theorem common (m b : Nat) :
    6*b = m + 2*b + b ↔ m = 3*b := by omega

section
variable {F : Type} [CommRing F]

/-- Summing the three dipole prices at the source gives its Gauss equation.
The source is one minus the uniform return at that booking. -/
theorem dipoles (c g x y z m b d source : F)
    (gauss : 4*m*(g-x)+4*b*(g-y)+8*d*(g-z) = source) :
    4*m*(2*c*(g-x))+4*b*(2*c*(g-y))+8*d*(2*c*(g-z)) = 2*c*source := by
  rw [← gauss]
  grind

/-- A common pair bill cannot distinguish opposite price shifts. -/
theorem opposite (f a bridge : F) :
    (f+a)+(f-a)+bridge = f+f+bridge := by grind

/-- Difference-only recovery. Here c and s are cosine and sine of the
standing angle, u and v are those of the charged increment. -/
theorem fringe (c s u v w : F) (clock : c*u - s*v = c*w) :
    c*(u-w) = s*v := by grind

/-- The neutral turn determines the ratio of work to the norm bound. -/
theorem dispersion (c s u x : F) (dwell : c*c+s*s = 1)
    (clock : u*u = c*c*(1-x)) : 1-u*u = s*s+c*c*x := by grind

/-- Signed response at the midpoint. The two orientations of the
mixed term give twice one oriented product. -/
theorem circulation (x y a b : F) :
    (-x*b + a*y) - (-y*a + b*x) = -2*(x*b-y*a) := by grind

/-- Probabilities of the two order flags account for both accepted paths. -/
theorem recombine (a b : F) :
    (a+b)^2 + (a-b)^2 = 2*(a^2+b^2) := by grind

end
end ReciprocalSeam.Guide.Bulk
