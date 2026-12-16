import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Electric inference of the last two face readings with unit calibrated face
weights and field step one third. The right curl has one unreported edge.
All other right-edge histories, the earlier magnetics and the electric
increment on the common edge are held. -/
namespace ReciprocalSeam.FaceDerivative

theorem missing_edge (l r l' r' x x' : ℝ)
    (curl : 3*(r'-r) = -(x'-x))
    (link : l'-r' = l-r) :
    r' = r-(x'-x)/3 ∧ l' = l-(x'-x)/3 := by
  constructor <;> linarith only [curl,link]

theorem price (b j : ℝ) :
    (b-j/3)^2 - b^2 = j^2/9 - 2*b*j/3 := by
  ring

/-- A common magnetic increment changes both logarithmic responses
while leaving their signed difference fixed for equal final inputs. -/
theorem contrast (n : ℝ) :
    ((1949+n)/243)^2 - (1949/243)^2 = n*(3898+n)/59049 := by
  ring

/-- Electric-only expression for the logarithmic derivative per face. -/
theorem diagnose (h inv X Y Z : ℝ) :
    inv*((-h*X)^2+(-h*(X+Y))^2+(-h*(X+Y+Z))^2) =
      (h^2*inv)*(X^2+(X+Y)^2+(X+Y+Z)^2) := by
  ring

assert_no_sorry missing_edge
assert_no_sorry price
assert_no_sorry contrast
assert_no_sorry diagnose

end ReciprocalSeam.FaceDerivative
