import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.CutAxes

/-- Average three cyclic placements of the blank/mark pair after a
real rotation. Its three principal minors equal the diagonal entries. -/
theorem terminal (a b c d e f g h i x : ℝ)
    (h1 : e*i-f*h=a) (h2 : a*i-c*g=e) (h3 : a*e-b*d=i) :
    ((e*i-f*h)*x+(a*i-c*g)*x+(a*e-b*d)*x)/3 = (a+e+i)*x/3 := by
  rw [h1,h2,h3]
  ring

/-- A trace is calibrated on the two quadratures of one pilot. -/
theorem read (a b t : ℝ) (pos : 0<a^2+b^2) :
    ((t*a)*a+(t*b)*b)/(a^2+b^2)=t := by
  rw [div_eq_iff (ne_of_gt pos)]
  ring

/-- At fixed total detuning, opposite carrier polarizations give the
first derivative i r u and the second derivative minus its squared slope. -/
theorem edge (u r : ℝ) :
    r*((1+u)/2)-r*((1-u)/2) = r*u ∧
    -(r*((1+u)/2))^2 + 2*r^2*((1+u)/2)*((1-u)/2)
      -(r*((1-u)/2))^2 = -(r*u)^2 := by
  constructor <;> ring

/-- Contract the two second derivatives and the pair of first derivatives.
The two marginal second moments are equal by the spin-one normalization. -/
theorem range (r s a b c g : ℝ)
    (x : 3*a=1) (y : 3*b=1) (z : 3*c=g) :
    -3*(-r^2*a-s^2*b+2*r*s*c) = r^2+s^2-2*g*r*s := by
  linear_combination r^2*x+s^2*y-2*r*s*z

/-- Normalized traces of a word of three turns and its reverse
isolate an oriented volume, in the chosen order convention. -/
theorem loop (x y d : ℝ) :
    (4*(x+y^3*d)^2-1)/3 - (4*(x-y^3*d)^2-1)/3 = 16*x*y^3*d/3 := by
  ring

/-- The order-two character is available from the measured order-one
trace; its five frequency modes cost no extra booked angle. -/
theorem character (x : ℝ) :
    (1+2*x)^2-(1+2*x)-1 = 1+2*x+2*(2*x^2-1) := by ring

assert_no_sorry terminal
assert_no_sorry read
assert_no_sorry edge
assert_no_sorry range
assert_no_sorry loop
assert_no_sorry character
end ReciprocalSeamV4.CutAxes
