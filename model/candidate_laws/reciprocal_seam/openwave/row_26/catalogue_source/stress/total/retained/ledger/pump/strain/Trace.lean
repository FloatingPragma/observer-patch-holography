import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite reductions for a clamped two-count oscillator comparison. -/
namespace ReciprocalSeam.StrainPrice
set_option autoImplicit false

/-- With a zero first input component, the first component at count two
recovers the trace of the retained block plus the round trip via the complement. -/
theorem receipt (a b d v loss : ℝ) :
    a*(b*v) + b*(d*v) + loss = (a+d)*(b*v) + loss := by ring

/-- The round trip is second order if both maps vanish at zero strain. -/
theorem leak (x y s : ℝ) : (s*x)*(s*y) = s^2*(x*y) := by ring

/-- The trace of R(u) J H' R(v) depends only on tr H' when
R(u), R(v) are planar rotations. -/
theorem insertion (a b c p q r s : ℝ) :
    (p*b-q*a)*r - (p*c-q*b)*s +
      (-q*b-p*a)*s + (-q*c-p*b)*r = -(q*r+p*s)*(a+c) := by ring

/-- No contribution from a change of local basis. -/
theorem commutator (a b c d e f g h : ℝ) :
    (a*e+b*g-e*a-f*c)+(c*f+d*h-g*b-h*d)=0 := by ring

/-- From the trace derivative at fixed interval to minus the derivative
of the price on the three-ticket covariance. -/
theorem price (w slope t : ℝ) (hw : w*w = 5)
    (response : slope = -(1/3)*(w/3)*t) :
    -(722/w)*t/2 = 3249/5*slope := by
  have h : w ≠ 0 := by intro hn; rw [hn] at hw; norm_num at hw
  have hd : 722 / w = (722/5)*w := by
    apply (div_eq_iff h).2
    rw [mul_assoc, hw]
    norm_num
  rw [hd, response]
  ring

assert_no_sorry receipt
assert_no_sorry leak
assert_no_sorry insertion
assert_no_sorry commutator
assert_no_sorry price
end ReciprocalSeam.StrainPrice
