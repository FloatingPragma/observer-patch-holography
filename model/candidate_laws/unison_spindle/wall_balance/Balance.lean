import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite implications for observer comparisons. The geometry, stress
assignment, angular integral identities and noise model remain premises. -/
namespace Spindle.WallBalance

/-- Four oppositely directed null readings remove the energy and currents. -/
theorem directional (energy j k x y : ℝ) :
    ((energy + 2*j + x) + (energy - 2*j + x)
    - (energy + 2*k + y) - (energy - 2*k + y)) / 2 = x - y := by
  ring

/-- Opposite boosts cancel time acceleration, drift and the reference term. -/
theorem boosts (a energy j k x y ref : ℝ) :
    ((a^2 * energy + 2*a*j + x - ref) + (a^2 * energy - 2*a*j + x - ref)
    - (a^2 * energy + 2*a*k + y - ref) - (a^2 * energy - 2*a*k + y - ref)) / 2 =
    x - y := by ring

/-- The two angular components of the gradient dyad have length equal to its power. -/
theorem gradient (x y : ℝ) :
    (x^2-y^2)^2 + (2*x*y)^2 = (x^2+y^2)^2 := by ring

/-- How changing only the time acceleration affects the rest-frame prediction. -/
theorem acceleration (a e f shift : ℝ) :
    e - f*(a+shift*f)/3 = (e-f*a/3) - shift*f^2/3 := by ring

/-- Squared norm of a trace-free two-dimensional tensor from two differences. -/
theorem norm (x y z : ℝ) :
    (x - (x+y)/2)^2 + (y - (x+y)/2)^2 + 2*z^2 =
      ((x-y)^2+(2*z)^2)/2 := by ring

/-- After the two sphere integrations by parts, the coefficient is
independent of the monopole and dipole. -/
theorem harmonic (power hessian gradient part : ℝ)
    (h₁ : hessian = 180 * power)
    (h₂ : gradient = 60 * power)
    (h₃ : part = gradient - hessian/6) : part = 30 * power := by linarith

/-- The measured bound follows even if other terms can supply part of the response. -/
theorem needed (q low residual missing coupling scale : ℝ)
    (nonneg : 0 ≤ coupling * scale) (measured : low ≤ q)
    (balance : coupling * scale * q ≤ residual + missing) :
    coupling * scale * low ≤ residual + missing := by
  exact le_trans (mul_le_mul_of_nonneg_left measured nonneg) balance

/-- On a nonconstant angular patch the tangential equation and the
normal momentum equation have to agree on an interval of values of f.
These are the first two derivatives with respect to those values. -/
theorem robin (a b f : ℝ) (nonzero : f ≠ 0)
    (first : 6*a*f^2+6*(b-1)*f = 0)
    (second : 12*a*f+6*(b-1) = 0) : b = 1 := by
  have h : (6*a*f+6*(b-1))*f = 0 := by linarith
  have e := (mul_eq_zero.mp h).resolve_right nonzero
  linarith

/-- At a spherical cut, this is the normal-normal Einstein constraint. -/
theorem normal (a b c d e : ℝ) :
    ((-a+2*c)^2 - (a^2-2*(b^2+d^2)+2*c^2)-2)/2 - e =
    c^2-2*a*c+b^2+d^2-1-e := by ring

/-- Time component of the integrated linearized momentum constraint. -/
theorem volume (change divergence power beta : ℝ)
    (closed : divergence = 0)
    (constraint : divergence-2*change = -beta*power/6) :
    change = beta*power/12 := by linarith

/-- A change of a mixed wall derivative can reverse the local rate. -/
theorem drift (left right a b x y : ℝ)
    (one : a-2*left=x) (two : b-2*right=y) :
    left-right=((a-b)-(x-y))/2 := by linarith

/-- Flat first three derivatives are sufficient to preserve the jet of each impulse. -/
theorem blend (u v : ℝ) (one : u + v = 1) :
    (3-2*u)*u^2+(3-2*v)*v^2 = 1 := by
  rw [show v = 1-u by linarith]
  ring

/-- The Gaussian test uses one inequality to eliminate the two unknown powers. -/
theorem order (a b m z w : ℝ) (positive : 0 ≤ w) (smaller : a ≤ b)
    (young : z ≤ w*a+m) : z-w*b ≤ m := by
  linarith [mul_le_mul_of_nonneg_left smaller positive]

assert_no_sorry directional
assert_no_sorry boosts
assert_no_sorry gradient
assert_no_sorry acceleration
assert_no_sorry norm
assert_no_sorry harmonic
assert_no_sorry needed
assert_no_sorry robin
assert_no_sorry normal
assert_no_sorry volume
assert_no_sorry drift
assert_no_sorry blend
assert_no_sorry order
#print axioms robin
#print axioms volume
#print axioms needed

end Spindle.WallBalance
