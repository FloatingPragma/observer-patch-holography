import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A sign on one marked colour. The registered exposures, calibrated
settings, channel correspondence and common preparations are inputs.
The identities concern records on fresh copies. -/
namespace ReciprocalSeamV4.Fringes

/-- Local X and Y outcomes x,y, with amplitudes a+ib and c+id at the
two queried sites and summed probability e for any other site. -/
noncomputable def joint (a b c d e x y : ℝ) : ℝ :=
  ((x*a+y*d)^2+(x*b-y*c)^2+e)/4

theorem marginal (a b c d e : ℝ) (prob : a^2+b^2+c^2+d^2+e=1) :
    joint a b c d e 1 1 + joint a b c d e 1 (-1) = 1/2 ∧
    joint a b c d e 1 1 + joint a b c d e (-1) 1 = 1/2 ∧
    joint a b c d e (-1) 1 + joint a b c d e (-1) (-1) = 1/2 ∧
    joint a b c d e 1 (-1) + joint a b c d e (-1) (-1) = 1/2 := by
  unfold joint
  refine ⟨?_,?_,?_,?_⟩
  all_goals rw [show e=1-a^2-b^2-c^2-d^2 by linarith]; ring

theorem correlation (a b c d e : ℝ) :
    joint a b c d e 1 1 - joint a b c d e 1 (-1) -
    joint a b c d e (-1) 1 + joint a b c d e (-1) (-1) =
    2*(a*d-b*c) := by unfold joint; ring

/-- The two real settings together read four times the product of
the sighting probabilities at the two sites. -/
theorem power (a b c d : ℝ) :
    (2*(a*c+b*d))^2+(2*(a*d-b*c))^2 = 4*(a^2+b^2)*(c^2+d^2) := by ring

/-- Copying the occupied alternative into a distinguishable record
removes the interference term but leaves the average count unchanged. -/
theorem leaf (l h : ℝ) :
    (l+h)^2/4-(l-h)^2/4=l*h ∧
    ((l+h)^2/4+(l-h)^2/4)/2=(l^2+h^2)/4 := by
  constructor <;> ring

/-- Mean square of two displacements, including an axial mismatch w. -/
theorem range (x w y z : ℝ) :
    ((x-w)^2+(y-z)^2+(x+w)^2+(y+z)^2)/2=x^2+y^2+z^2+w^2 := by ring

theorem sameLocation (x y z : ℝ) :
    (x=0 ∧ y-z=0 ∧ y+z=0) ↔ x=0 ∧ y=0 ∧ z=0 := by
  constructor
  · rintro ⟨a,b,c⟩
    exact ⟨a,by linarith,by linarith⟩
  · rintro ⟨a,b,c⟩
    exact ⟨a,by linarith,by linarith⟩

/-- Sum of the squared projections for the twelve two-write bearings.
The axial unit is sqrt(3), the other units are one. With transverse
weight 5/36 each and tilted weight 2/36 each the mean square projected
on a unit direction is 4/3, a third of the squared range. -/
theorem angular (a x y z : ℝ) (h : a^2=3) :
    (10*((2*y)^2+(2*z)^2)+
    4*((a*x+y)^2+(a*x-y)^2+(a*x+z)^2+(a*x-z)^2))/36 =
    4*(x^2+y^2+z^2)/3 := by
  have p : a^2*x^2=3*x^2 := by rw [h]
  linarith only [p]

theorem velocity (m u v : ℝ) :
    ((m+2*(u+v))-(m+2*u))/2=v ∧
    ((m-2*(u+v))-(m-2*u))/2= -v := by
  constructor <;> ring

/-- An aligned unbooked transfer between layers includes the normal
height. Its square is exactly one for the calibrated arms. -/
theorem crossing (c : ℝ) :
    (1+c)/2*(1/3+1)+(1-2*c)/3=1 := by ring

assert_no_sorry marginal
assert_no_sorry correlation
assert_no_sorry power
assert_no_sorry leaf
assert_no_sorry range
assert_no_sorry sameLocation
assert_no_sorry angular
assert_no_sorry velocity
assert_no_sorry crossing
end ReciprocalSeamV4.Fringes
