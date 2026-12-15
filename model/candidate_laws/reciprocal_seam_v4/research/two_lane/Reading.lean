import Init

/-!
Scalar steps in the two-lane comparison. The detector model, phase
branches and identification of a spatial rotation are separate questions.
-/
namespace ReciprocalSeam.TwoLane
open Lean.Grind
variable {F : Type} [CommRing F]

/-- At each pitch the two axial entries are d and e. On the chosen
lane parity, the diagonal entries have opposite signs. -/
theorem square (m d e a b : F) :
    let x := m*a + d*b
    let y := e*a - m*b
    (m*x + d*y = (m^2 + d*e)*a) ∧ (e*x - m*y = (m^2 + d*e)*b) := by
  constructor <;> grind

/-- Two calibrated first-branch measurements remove the travelling contribution. -/
theorem gap (m d e x y : F) (charged : x^2 = m^2+d*e) (neutral : y^2 = d*e) :
    x^2-y^2 = m^2 := by
  rw [charged, neutral]
  grind

/-- The extra guide price f splits the two work readings and cancels in the pair. -/
theorem bills (g f : F) :
    let add := (4*g+f) - 3*g
    let take := 3*g - (2*g+f)
    add+take = 2*g ∧ add-take = 2*f := by
  constructor <;> grind

/-- Each increment has an opposite change on the supply trunk. -/
theorem electric (k q : F) :
    ((k+1)*q)^2 - (k*q)^2 + ((-k)*q)^2 - ((-k-1)*q)^2 = 0 := by
  grind

/-- The generator at the intermediate booking drops out for an unchanged
expectation during the intervening constant exposure. -/
theorem switches (a b c d : F) (preserves : b = c) : (b-a)+(d-c)=d-a := by
  grind

/-- Two cell-preserving matrices commuting with a lane swap commute with each other. -/
theorem abelian (a b c d x y : F) :
    a*(c*x+d*y)+b*(d*x+c*y) = c*(a*x+b*y)+d*(b*x+a*y) ∧
    b*(c*x+d*y)+a*(d*x+c*y) = d*(a*x+b*y)+c*(b*x+a*y) := by
  constructor <;> grind

/-- Propagating a real row cannot distinguish opposite imaginary coherences. -/
theorem invisible (a b u v x y : F) :
    (a*u+b*v)^2+(a*x+b*y)^2 = (a*u+b*v)^2+(a*(-x)+b*(-y))^2 := by
  grind

end ReciprocalSeam.TwoLane
