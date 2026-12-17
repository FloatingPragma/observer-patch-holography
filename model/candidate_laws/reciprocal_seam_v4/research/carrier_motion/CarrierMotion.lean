import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Scalar identities for the carrier comparison. The detector and transport
premises, the native port pairs and the ordered record clock are external.
See OPH.PortGramRepairBand.portGram_eq_four_p3 for the slow projector. -/
namespace ReciprocalSeamV4.CarrierMotion

/-- Difference of the two opposite projective colour frequencies. -/
theorem signedRead (c : ℝ) :
    ((1+c)/2)^2 - ((1-c)/2)^2 = c := by ring

/-- An antisymmetric linear end reading normalized on opposite reports. -/
theorem reciprocal (a b : ℝ) (rev : a+b=0) (unit : a-b=1) (x y : ℝ) :
    a*x+b*y=(x-y)/2 := by
  have ha : a=1/2 := by linarith
  have hb : b= -1/2 := by linarith
  rw [ha,hb]
  ring

/-- A scalar component of the position inferred from electric changes.
The electric mean on a link is the cumulative probability to its left.
Use these probabilities either for sharp outcomes or separate copies. -/
theorem position (p q r s t a b c d : ℝ) (h : p+q+r+s+t=1) :
    (1-p)*a+(1-(p+q))*b+(1-(p+q+r))*c+(1-(p+q+r+s))*d =
    q*a+r*(a+b)+s*(a+b+c)+t*(a+b+c+d) := by
  linear_combination -(a+b+c+d)*h

theorem velocity (x y o r : ℝ) :
    (r*y+o)-(r*x+o)=r*(y-x) := by ring

def gram (aa bb cc ab ac bc : ℝ) : ℝ :=
  aa*bb*cc + 2*ab*ac*bc - aa*bc^2 - bb*ac^2 - cc*ab^2

theorem plane (u v x y z w : ℝ) :
    gram (u^2+v^2) (x^2+y^2) (z^2+w^2)
      (u*x+v*y) (u*z+v*w) (x*z+y*w) = 0 := by
  unfold gram
  ring

/-- c is the positive inverse square root of five. -/
theorem rank (c : ℝ) (hc : 5*c^2=1) (hp : 0<c) :
    let a := (1+c)/2
    gram 1 a a a 0 (a/2) = (1-c)/40 ∧ 0 < gram 1 a a a 0 (a/2) := by
  dsimp
  have he : gram 1 ((1+c)/2) ((1+c)/2) ((1+c)/2) 0 (((1+c)/2)/2) =
      (1-c)/40 := by
    unfold gram
    linear_combination (-(3+2*c)/80)*hc
  rw [he]
  exact ⟨rfl, by nlinarith⟩

/-- Squared fraction in the new direction is positive. -/
theorem altitude (c : ℝ) (hc : 5*c^2=1) :
    let a := (1+c)/2
    (a-a^2)*((1-c)/8)=(1-c)/40 := by
  dsimp
  linear_combination ((c-1)/160)*hc

assert_no_sorry signedRead
assert_no_sorry reciprocal
assert_no_sorry position
assert_no_sorry velocity
assert_no_sorry plane
assert_no_sorry rank
assert_no_sorry altitude

/-- At the Level 3 junction, c is the positive inverse square root of five.
The first leaf is the one used to balance the exterior. -/
theorem junctionRank (c : ℝ) (hc : 5*c^2=1) (hp : 0<c) :
    let a := (1+c)/2
    gram a 1 1 (-a) 0 (-c) = (1-c)/10 ∧ 0 < gram a 1 1 (-a) 0 (-c) := by
  dsimp
  have he : gram ((1+c)/2) 1 1 (-((1+c)/2)) 0 (-c) = (1-c)/10 := by
    unfold gram
    linear_combination (-(3+2*c)/20)*hc
  rw [he]
  exact ⟨rfl, by nlinarith⟩

/-- Solve the three signed leaf changes for the three input imbalances.
The nonzero responses come from the balanced-pair experiment. The caller
must check the resulting imbalances lie within the mixing interval. -/
theorem junctionInverse (p h k l x y z : ℝ) (hh : h ≠ 0) (hk : k ≠ 0) (hl : l ≠ 0) :
    let a := x/h
    let b := (y+p*x)/k
    let c := (z+p*x+p*y)/l
    a*h=x ∧ -p*a*h+b*k=y ∧ -p*(1-p)*a*h-p*b*k+c*l=z := by
  dsimp
  have hx := div_mul_cancel₀ x hh
  have hy := div_mul_cancel₀ (y+p*x) hk
  have hz := div_mul_cancel₀ (z+p*x+p*y) hl
  refine ⟨hx, ?_, ?_⟩
  · linear_combination -p*hx + hy
  · linear_combination -p*(1-p)*hx - p*hy + hz

assert_no_sorry junctionRank
assert_no_sorry junctionInverse

end ReciprocalSeamV4.CarrierMotion
