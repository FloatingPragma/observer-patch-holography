import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.ElevenChart

/-- The star of a harmonic linear reading squared is a local sum of squares. -/
theorem star (a b c d : ℝ) (h : b+c+d=3*a) :
    b^2+c^2+d^2-3*a^2 = (b-a)^2+(c-a)^2+(d-a)^2 := by
  linear_combination 2*a*h

/-- A, BCD and E stars, contracted with any coordinate functional.
    The detector relation holds for every square, hence for mixed products too. -/
theorem extension (x y z t : ℝ) (h : t^2 = 3/40) :
    let g := -x/2+t*(x-6*y+z)
    let f := z/2+t*(z-x)
    (-10)*(x^2+g^2+(-x-g)^2) +
      9*(x^2+4*y^2+z^2+(x-y)^2+(y-z)^2)
      -10*(z^2+f^2+(z-f)^2)=0 := by
  dsimp
  linear_combination (-20*((x-6*y+z)^2+(z-x)^2))*h

/-- The sole surviving relation with GA and AB forces D to coincide with E. -/
theorem collapsed (e d f h : ℝ) (mean : d+f+h=3*e)
    (square : d^2+f^2+h^2=3*e^2) : d=e := by
  nlinarith [star e d f h mean, sq_nonneg (f-e), sq_nonneg (h-e)]

/-- Every linear tap obeying the shared relation has a unique last response. -/
theorem held (a b c : ℝ)
    (h : a - 10*b=0) (k : a-10*c=0) : b=c := by linarith

/-- Vanishing cofactors for the four-channel calculation force the middle weight to vanish. -/
theorem middle (u v w : ℝ)
    (a : 2*u*v*w=0)
    (b : 2*v*(u*v+2*u*w+v*w)=0)
    (c : 2*v*(11*u*v+12*u*w+10*v*v+11*v*w)=0) : v=0 := by
  have e : v^3=0 := by linear_combination (c-11*b+10*a)/20
  by_contra hv
  exact (pow_ne_zero 3 hv) e

/-- The two possible hyperplanes when the end weights have opposite sign. -/
theorem split (x z r : ℝ) :
    x^2 + (x-r)^2 + r^2 - (z^2 + (z-r)^2 + r^2) =
      2*(x-z)*(x+z-r) := by ring

/-- AB equates the first two weights. Test in a direction normal to the E
    star, then a direction that resolves DE. -/
theorem added_reading (u v w m n a b : ℝ)
    (hab : -u+v=0) (hp : 0<m+n) (ht : 0<b)
    (normal : u*m+v*n=0) (along : u*a+w*b=0) :
    u=0 ∧ v=0 ∧ w=0 := by
  have eq : v=u := by linarith
  subst v
  have z : u*(m+n)=0 := by linarith
  have hu := (mul_eq_zero.mp z).resolve_right (ne_of_gt hp)
  subst u
  have hw : w*b=0 := by linarith
  exact ⟨rfl, rfl, (mul_eq_zero.mp hw).resolve_right (ne_of_gt ht)⟩

assert_no_sorry star
assert_no_sorry extension
assert_no_sorry collapsed
assert_no_sorry held
assert_no_sorry middle
assert_no_sorry split
assert_no_sorry added_reading

end ReciprocalSeamV4.ElevenChart
