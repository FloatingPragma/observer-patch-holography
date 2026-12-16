import Init

/-!
Scalar steps in the charge, price and optical comparisons.
The frame permutations and Hilbert-space argument are in the package.
-/
namespace ReciprocalSeam.FrameMeter
open Lean.Grind
variable {F : Type} [CommRing F]

-- Plus and minus are the two transfer weights of this singular pair.
theorem paid (plus minus E m b delta : F)
    (norm : plus+minus = 1) (diagonal : (plus-minus)*E = m) :
    plus*(E+delta+b)-minus*(E+delta-b) =
    m+b+(plus-minus)*delta := by
  calc
    _ = (plus-minus)*E + (plus+minus)*b + (plus-minus)*delta := by grind
    _ = _ := by rw [diagonal, norm]; grind

theorem differences (y z m a b d : F)
    (left : y = m + d*a) (right : z = m + d*b) :
    z-y = (b-a)*d ∧ b*y-a*z = (b-a)*m := by grind

-- Null-arm work cancels in the signed difference.
theorem refusal (p plus minus : F) :
    let idle := p*plus+(1-p)*minus
    plus+idle-(minus+idle) = plus-minus := by dsimp; grind

-- p is the initial occupation, m the signed diagonal, E the
-- absolute line. This identity concerns one mode at balance.
theorem swap (p m E : F) (occupied : (1-2*p)*E = m) :
    E*((1-p)*E + 2*p*(1-p)*E - m*(1-p)) = E^2-m^2 := by
  rw [← occupied]
  grind

theorem standing (x y z : F) :
    (x*y*z)^2 = (x*x)*(y*y)*(z*z) := by grind

-- A clock and a ruler form a Lorentz transformation only under
-- the stated relation on their phase slopes.
theorem phase (a b e k : F) (unit : a*a-b*b = 1) :
    (a*e-b*k)^2-(a*k-b*e)^2 = e^2-k^2 := by
  calc
    _ = (a*a-b*b)*(e^2-k^2) := by grind
    _ = _ := by rw [unit]; grind

theorem neutralSubtraction (e m s n : F) (cost : e^2 = m^2+s^2) :
    n^2*(e^2-s^2) = (n*m)^2 := by rw [cost]; grind

end ReciprocalSeam.FrameMeter
