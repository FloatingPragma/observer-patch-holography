import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace OPH.ConeSource

set_option autoImplicit false

/-- A circulation on an ordinary face starts with unit electric potential.
Reconstruct the next potential from the local magnetic reading. -/
theorem loop_record (x prev b b' lam : ℝ)
    (prior : x = prev + b/3)
    (update : b' = b - lam*x/3) :
    x + b'/3 = 2*x - prev - lam*x/9 := by
  linarith

/-- Static rejection. A constant zero-frequency component does not
affect a difference of two local readings at equal wave weight. -/
theorem cancellation (p q k l offset : ℝ) :
    (12*(p+offset)-4*k) - (12*(q+offset)-4*l) = (12*p-4*k)-(12*q-4*l) := by
  ring

/-- The two measured response channels have the indicated first variations
on the smooth branch. Their combination gives exactly the contraction from
the six-site release. The identification of these derivatives with the
kernel, and the smooth continuation, are separate hypotheses. -/
theorem scalar_derivative (p k : ℝ → ℝ) (a b r gain : ℝ)
    (hp : HasDerivAt p (-3*a) r) (hk : HasDerivAt k (6*b) r) :
    HasDerivAt (fun t => (-gain/192)*(12*p t-4*k t))
      ((gain/12)*(9/4*a+3/2*b)) r := by
  have h := ((hp.const_mul 12).sub (hk.const_mul 4)).const_mul (-gain/192)
  convert h using 1
  ring

/-- The two coefficients are forced when the two diagonal variations
may be tested separately, at the fixed overall normalization. -/
theorem unique (u v : ℝ)
    (match_all : ∀ a b : ℝ, -(u*(-3*a)+v*(6*b))/192 = (9/4*a+3/2*b)/12) :
    u = 12 ∧ v = -4 := by
  constructor <;> linarith only [match_all 1 0, match_all 0 1]

/-- On the regular smooth cone the diagonal image has weight z=cosh(t/2),
w=cosh(t). The same kernel yields the measured energy-independent source. -/
theorem image (r z w g : ℝ) (hr : 0 < r) (hz : 0 < z) :
    12*(3*g/(4*r*z)) - 4*(-3*g*w/(2*r*z)) = (g/r)*(9+6*w)/z := by
  field_simp
  ring

/-- Two radii determine the coefficient of a constant plus 1/r without
using an acceleration or the undisturbed offset. -/
theorem shell_pair (x y g q c : ℝ)
    (hx : 0 < x) (hy : x < y) (hg : 0 < g) :
    ((c + g*q/x)-(c + g*q/y))/(g*(1/x-1/y)) = q := by
  have h1 : 0 < y := hx.trans hy
  have h2 := one_div_lt_one_div_of_lt hx hy
  apply (div_eq_iff (mul_ne_zero hg.ne' (sub_pos.mpr h2).ne')).mpr
  field_simp
  ring

assert_no_sorry loop_record
assert_no_sorry cancellation
assert_no_sorry scalar_derivative
assert_no_sorry unique
assert_no_sorry image
assert_no_sorry shell_pair
end OPH.ConeSource
