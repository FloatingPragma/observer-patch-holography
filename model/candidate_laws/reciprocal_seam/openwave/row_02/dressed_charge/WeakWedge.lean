import Lean

/-!
For a transposition σ the change x - σx is a multiple of one edge
difference. Paired transport uses this rank-one fact. The last theorem
uses only intensities of four one-charge inputs at each output.
-/
namespace ReciprocalSeam.WeakWedge
open Lean.Grind

variable {F : Type} [CommRing F]

def det (x y z w : F) : F := x*w - y*z

/-- At outputs i,j let the rows of two incident columns be (x,y),(z,w).
Their changes under I - σ are c(a,b) and d(a,b), respectively.
The right side is the action of I + t (I - ⋀²σ) on the minor. -/
theorem pulse (x y z w a b c d t : F) :
    det (x+t*c*a) (y+t*c*b) (z+t*d*a) (w+t*d*b) =
      (1+t)*det x y z w - t*det (x-c*a) (y-c*b) (z-d*a) (w-d*b) := by
  unfold det
  grind

/-- A diagonal phase on each site multiplies each minor by the product. -/
theorem field (x y z w a b : F) :
    det (a*x) (a*y) (b*z) (b*w) = a*b*det x y z w := by
  unfold det
  grind

/-- The measured squared prices on the three outgoing spokes. Multiply
by four to use charges in units of e. The hub contributes no local shift. -/
theorem matching :
    ∀ b h z : Bool,
    let x := (b.toNat : Int)
    let y := (h.toNat : Int)
    let u := (z.toNat : Int)
    let common := 9 + 3*(u-x-y)
    (2-x)^2 + (2-y)^2 + (-1-u)^2 = common ∧
    (2-x)^2 + 3*(1-y)^2 + (-1-u)^2 + 1 = common := by
  decide +kernel

def power (a b : F) : F := a*a+b*b

/-- Subtract the single intensities from twice the intensity on
the normalized sum. Inputs here are the unnormalized quadratures. -/
def realReading (a b c d : F) : F := power (a+c) (b+d) - power a b - power c d

def imagReading (a b c d : F) : F := power (a-d) (b+c) - power a b - power c d

/-- The squared modulus of the complex minor at two sites, from four
intensity readings per site. The common phase of either column cancels. -/
theorem forecast (a b c d e f g h : F) :
    2 * power (a*g-b*h-c*e+d*f) (a*h+b*g-c*f-d*e) =
    2 * (power a b * power g h + power c d * power e f) -
      (realReading a b c d * realReading e f g h +
       imagReading a b c d * imagReading e f g h) := by
  unfold realReading imagReading power
  grind

end ReciprocalSeam.WeakWedge
