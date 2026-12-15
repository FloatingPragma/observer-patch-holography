import Init

/-!
Scalar steps in the order, dispersion and work comparisons.
Unitary evolution, the detector hypotheses and the statistical bounds are
separate parts of the argument.
-/
namespace ReciprocalSeam.ContactOrder
open Lean.Grind
variable {F : Type} [CommRing F]

/-- Initial-end price after one outward and one inward electric reading. -/
theorem step (e q : F) : e^2 - (e-q)^2 = q*(2*e-q) := by
  grind

/-- Only the transferred fraction p contributes to the order contrast. -/
theorem joint (p c s : F) :
    1-((1-p)+p*c) = p*(1-c) ∧ (1-p)*0+p*s = p*s := by
  constructor <;> grind

/-- In a two-by-two special unitary write W = a I + i(x X + y Y + z Z).
The real part of (c+i s) W Z has entries c*a-s*z, -c*a-s*z
and an off-diagonal of squared magnitude c²(x²+y²). -/
theorem leakage (c x y : F) :
    (c*y)^2+(c*x)^2 = c^2*(x^2+y^2) := by
  grind

theorem scalar (s a z : F) :
    0*a-s*z = -s*z ∧ -(0*a)-s*z = -s*z := by
  constructor <;> grind

theorem reversal (g d : F) :
    g*(1+d)+g*(1-d) = 2*g := by
  grind

/-- Expand the sum and the three pairwise products with uᵢ = 1−cos qᵢ. -/
theorem bands (a b c d g x : F)
    (hx : x = (2*a-a^2)+(2*b-b^2)+(2*c-c^2)) :
    (d-g*(a+b+c))^2+g^2*x =
      d^2+2*g*(g-d)*(a+b+c)+2*g^2*(a*b+b*c+a*c) ∧
    d^2+g^2*((a+b+c)^2+x) =
      d^2+2*g^2*(a+b+c+a*b+b*c+a*c) := by
  rw [hx]
  constructor <;> grind

/-- A spin-independent shift along the scalar return changes the slope. -/
theorem equal_slope (g x : F) (h : g*(g-x) = g^2) : g*x = 0 := by
  grind

theorem drift (m x : F) :
    (m+x)^2-(m-x)^2 = 4*m*x := by
  grind

/-- Eliminate both unknowns from the two axial fringe frequencies. -/
theorem lines (a b v d : F)
    (ha : a^2 = d^2+2*v^2) (hb : b^2 = d^2+4*v^2) :
    2*a^2-b^2 = d^2 ∧ b^2-a^2 = 2*v^2 := by
  rw [ha, hb]
  constructor <;> grind

/-- Work on a selected slot plus the store and all remaining modes. -/
theorem balance (c d f r t w : F) :
    (c+d)*r-(c+f)*t+c*(t-r)+w = d*r-f*t+w ∧
    -(c-d)*r+(c-f)*t+c*(r-t)+w = d*r-f*t+w := by
  constructor <;> grind

end ReciprocalSeam.ContactOrder
