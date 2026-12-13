import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Phase
set_option autoImplicit false

/-- Changes of the two loop squares determine both electric traces. -/
theorem raw (x d v w : ℝ) (hx : 3*x=4*v+7*w) (hd : d=7*w) :
    (3*x-d)/4=v ∧ d/7=w := by
  constructor <;> linarith

/-- Even if the endpoint law changes, its mean square fixes a linear target.
Here u is the squared cosine at the endpoint. -/
theorem price (h u v p : ℝ) (hu : p*u+(1-p)*v=1/2) :
    p*(2*h*u)+(1-p)*(2*h*v)=h := by
  nlinarith [congrArg (fun z : ℝ => 2*h*z) hu]

/-- Curvature times the product of distances to consecutive grid points
bounds the interpolation error. Here the grid has 200 subintervals. -/
theorem interpolation (x a b : ℝ) (h : b-a=1/200) :
    (1/5)*(x-a)*(b-x)/2 ≤ 1/1600000 := by
  have hb : b=a+1/200 := by linarith
  rw [hb]
  nlinarith [sq_nonneg (x-a-1/400)]

/-- The simultaneous four-character reading has enough margin for
both bank errors and an additional error of one part per million. -/
theorem simultaneous (h e f g : ℝ) (hh : 1/1440 < h)
    (he : -32/1000000 ≤ e) (hf : f ≤ 32/1000000)
    (hg : -534/1000000 ≤ g) : 0 < h+e-f+g := by linarith

/-- A quadratic factor removes a whole harmonic, leaving its offset at
every starting age. Only the final product needs positive coefficients. -/
theorem cancellation (r x y z d : ℝ) (h : r < 1)
    (recurrence : z-d=2*r*(y-d)-(x-d)) :
    (x-2*r*y+z)/(2-2*r)=d := by
  have hd : 2-2*r ≠ 0 := by linarith
  rw [div_eq_iff hd]
  linarith

/-- Fourth and eighth moments used by the timing average. -/
theorem powerReduction (x : ℝ) :
    let a := 2*x^2-1
    let b := 2*a^2-1
    let c := 2*a*b-a
    let d := 2*b^2-1
    8*x^4=3+4*a+b ∧ 128*x^8=35+56*a+28*b+8*c+d := by
  dsimp
  constructor <;> ring

assert_no_sorry powerReduction
assert_no_sorry raw
assert_no_sorry price
assert_no_sorry interpolation
assert_no_sorry simultaneous
assert_no_sorry cancellation
end ReciprocalSeam.Phase
