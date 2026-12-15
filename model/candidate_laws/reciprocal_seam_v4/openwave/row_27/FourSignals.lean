import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! The finite arithmetic of the eight comparisons, in centred units.
No identification of physical contacts with ordered sign responses. -/
namespace ReciprocalSeam.FourSignals

/-- One Cartesian component of the sixteen signed interval derivatives.
The left offsets are ±a, ±c. The right offsets are ±e, ±g. Each
endpoint can have its own displacement. Sum with signs for the metric. -/
theorem displacements (a c e g u v w x p q r s : ℝ) :
    ((a-e)*(u-p)+(a+e)*(u-q)-(a-g)*(u-r)-(a+g)*(u-s)) +
    ((-a-e)*(v-p)+(-a+e)*(v-q)-(-a-g)*(v-r)-(-a+g)*(v-s)) -
    ((c-e)*(w-p)+(c+e)*(w-q)-(c-g)*(w-r)-(c+g)*(w-s)) -
    ((-c-e)*(x-p)+(-c+e)*(x-q)-(-c-g)*(x-r)-(-c+g)*(x-s)) = 0 := by
  ring

/-- In one chart a fourth point null to the two y relays and
the positive z relay is also null to the negative z relay. -/
theorem last (t x y z : ℝ)
    (e : t^2 = x^2+(y-1)^2+z^2)
    (f : t^2 = x^2+(y+1)^2+z^2)
    (g : t^2 = x^2+y^2+(z-1)^2) :
    t^2 = x^2+y^2+(z+1)^2 := by
  linear_combination e + f - g

/-- Squared margins for E, F, G and H in each of the two sectors. -/
theorem sectors (t d y : ℝ) (height : t^2=(5/4:ℝ)^2 + 2*d^2 + 2*d)
    (sign : y^2=d^2) :
    t^2-((3/4:ℝ)^2+(y-1)^2+d^2) = 2*(d+y) ∧
    t^2-((3/4:ℝ)^2+(y+1)^2+d^2) = 2*(d-y) ∧
    t^2-((3/4:ℝ)^2+y^2+(-d-1)^2) = 0 ∧
    t^2-((3/4:ℝ)^2+y^2+(-d+1)^2) = 4*d := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linear_combination height - sign

/-- Calibrating one shell from the entropy difference and retaining
the same mass in a light measurement removes the unknown coupling. -/
theorem transfer (e k η μ v t w : ℝ)
    (shell : η*v=k*e) (strength : 4*η*μ=e) (arrival : t=w*μ) :
    η*(4*k*t-w*v)=0 := by
  linear_combination 4*k*η*arrival + k*w*strength - w*shell

assert_no_sorry displacements
assert_no_sorry last
assert_no_sorry sectors
assert_no_sorry transfer

end ReciprocalSeam.FourSignals
