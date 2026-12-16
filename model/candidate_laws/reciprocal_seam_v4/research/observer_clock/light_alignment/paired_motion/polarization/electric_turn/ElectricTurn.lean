import Init

/-!
Scalar parts of the electric turn. Write the two rows of the transfer
as (a+ib, c+id), (c-id, -a+ib). The paired slots are orthogonal with
equal norms. The detector and spectral estimates are in READOUT.md.
-/
namespace ReciprocalSeam.ElectricTurn
open Lean.Grind

variable {F : Type} [CommRing F]

theorem orthogonal (a b c d : F) :
    (a*c + b*d + (-a)*c - b*d = 0) ∧
    (a*d - b*c + c*b - d*a = 0) := by grind

def norm (a b c d : F) := a*a + b*b + c*c + d*d

theorem polar (a b c d e f g h : F) :
    norm (a+e) (b+f) (c+g) (d+h) - norm a b c d - norm e f g h =
      2 * (a*e+b*f+c*g+d*h) := by
  unfold norm
  grind

theorem slope (x a b : F) :
    8 * (a*x + b*x^3) - (a*(2*x) + b*(2*x)^3) = 6*a*x := by grind

-- Four real components of the first row of the first transfer's
-- adjoint times the second transfer.
theorem composition (a b c d e f g h : F) :
    norm (a*e+b*f+c*g+d*h) (a*f-b*e-c*h+d*g)
      (a*g+b*h-c*e-d*f) (a*h-b*g+c*f-d*e) =
    norm a b c d * norm e f g h := by
  unfold norm
  grind

theorem triple (p : F) :
    p * (1 + (1-p) + (1-p)^2) + (1-p)^3 = 1 := by grind

-- The first row of the square of a unit rotation with rows
-- (a+ib, c+id), (-c+id, a-ib). Include the scalar cross term.
theorem turnSign (a b c d : F) (h : norm a b c d = 1) :
    a*a-b*b-c*c-d*d + 1 = 2*a*a ∧
    a*c-b*d+c*a+d*b = 2*a*c ∧
    a*d+b*c-c*b+d*a = 2*a*d := by
  unfold norm at h
  grind

theorem snap (x : F) :
    (2-2*x)*(2+2*x) = 4*(1-x*x) := by grind

-- Each real current component changes its cubic reading by m² times
-- its linear reading. Sum this four times for the observed strengths.
theorem cubicPrice (a b m : F) :
    ((a+(b+m*m*a))^2 - (a-(b+m*m*a))^2) -
      ((a+b)^2 - (a-b)^2) = 4*a^2*m^2 := by grind

theorem activeOffset (a m u : F) :
    ((u-m)^2 + (u-m)*(u+m) + (u+m)^2)*a - m*m*a = 3*u*u*a := by grind

end ReciprocalSeam.ElectricTurn
