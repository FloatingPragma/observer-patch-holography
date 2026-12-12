import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Six-site impulse from signed material comparisons. -/
namespace OPH.ReciprocalSeam.ClockGradient

/-- Signed quadrature inputs isolate the one-seam visibility. -/
theorem quadrature (f t : ℝ) :
    (1 + f * Real.sin t)/2 - (1 - f*Real.sin t)/2 = f*Real.sin t := by ring

/-- One real mode of the three-edge circulation. -/
theorem corner_cost (x y : ℝ) :
    (x+y)^2 = 2*x^2 + 2*y^2 - (x-y)^2 := by ring

theorem corner_gain (k x y z : ℝ) :
    Real.exp (-k*(2*x + 2*y - z)) =
    (Real.exp (-k*x)*Real.exp (-k*y))^2 / Real.exp (-k*z) := by
  rw [show -k*(2*x+2*y-z) = ((-k*x)+(-k*y))+((-k*x)+(-k*y))-(-k*z) by ring,
      Real.exp_sub, Real.exp_add, Real.exp_add, pow_two]

/-- One ordered pair of alternatives in the three matching reader. -/
theorem velocity_flag (x y f : ℝ) :
    3/4 * (Real.sqrt 3*x * (Real.sqrt 3*y)*f / 54) = x*y*f/24 := by
  have h : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  linear_combination x*y*f/72*h

/-- Odd and even two-step terms of a source switch under two real
    launch ensembles with identical one-step sign means. -/
theorem tied_work (E F a : ℝ) :
    (2*(E-F)+(E+F))/3 = E-F/3 ∧
    (4*(E-F)+2*(E+F))/6 = E-F/3 ∧
    (2*a+4*(-a))/6 = -(a/3) := by
  refine ⟨?_, ?_, ?_⟩ <;> ring

/-- For a symmetric covariance kernel H, let T_ijk be its x_i y_j y_k
    derivative at the diagonal. For the chosen axis write p = T_abb,
    q = T_bab, summed over b. Then d_a tr D = 2q, div D = p + q. -/
theorem covariance_gradient (g p q : ℝ) :
    let dTraceV := g/8*(2*q)
    let divV := g/8*(2*q - (p+q))
    5/4*dTraceV - 3/2*divV = g/12 * (9/4*p + 3/2*q) := by
  dsimp
  ring

theorem radial_velocity (h t A B : ℝ) :
    let radial := h*t^3*(B+A)/8
    let angular := h*t^3*(B-A)/8
    (5*radial-angular)/4 = h*t^3*(9*A+6*B)/48 := by
  dsimp
  ring

/-- Radial and transverse recoil give conflicting candidate lapse
    derivatives even on one charge branch. -/
theorem recoil_split {h A : ℝ} (B : ℝ) (hh : 0 < h) (ha : 0 < A) :
    h*(B-A/2)/6 < h*(B+A/2)/6 := by
  have : 0 < h*A := mul_pos hh ha
  linarith

assert_no_sorry quadrature
assert_no_sorry corner_cost
assert_no_sorry corner_gain
assert_no_sorry velocity_flag
assert_no_sorry tied_work
assert_no_sorry covariance_gradient
assert_no_sorry radial_velocity
assert_no_sorry recoil_split

end OPH.ReciprocalSeam.ClockGradient
