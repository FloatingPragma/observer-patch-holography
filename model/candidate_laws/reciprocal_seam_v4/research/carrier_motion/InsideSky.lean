import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Algebra used by the observer-centred reconstruction. The angular
integral, the choice of instrument and its physical calibration are
external hypotheses. -/

namespace ReciprocalSeamV4.InsideSky

/-- Compare three distinct centre delays before and after the same
dilation. x, y, z are the corresponding positive amplitude ratios. -/
theorem scale (x y z r : ℝ) (hx : 0 < x) (hy : 0 < y) (hr : 0 < r)
    (xy : x*y = r^2) (xz : x*z = r^2) (yz : y*z = r^2) : x = r := by
  have h : y = z := mul_left_cancel₀ hx.ne' (xy.trans xz.symm)
  rw [← h] at yz
  have i : x = y := mul_right_cancel₀ hy.ne' (xy.trans yz.symm)
  rw [← i] at yz
  have e : (x-r)*(x+r) = 0 := by nlinarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp e).resolve_right (by linarith))

/-- Comparing two distinct radial endpoints of the angular primitive.
The variables are scalar. The identity extends to complex regulators. -/
theorem average (a b : ℝ) (hb : b ≠ 0) (hp : a+b ≠ 0) (hm : a-b ≠ 0) :
    (1/(a-b)-1/(a+b))/(2*b) = 1/((a-b)*(a+b)) := by
  field_simp
  ring

/-- Write the interval of two affine cuts in stationary variables.
u, v are squared radii, w is the mutual scalar product. -/
theorem interval (m n u v w q p : ℝ) (hq : q^2 = 1-u) (hp : p^2 = 1-v) :
    (m-n)^2 - (m^2*u+n^2*v-2*m*n*w) =
      (m*q)^2+(n*p)^2-2*m*n*(1-w) := by
  rw [mul_pow, mul_pow, hq, hp]
  ring

/-- At a common cut the time-independent displacement in y becomes
a displacement inversely proportional to the local mean delay. -/
theorem recenter (a m b y : ℝ) (ha : a ≠ 0) (hm : m ≠ 0) :
    a*(y+b)/(a*m) = y/m + b/m := by
  field_simp

/-- Static radius and proper time in units of the vacuum scale.
Here s is the increment of log time, d the radial increment and
t the increment of static time. -/
theorem static (x q d s t : ℝ) (h : q^2 = 1-x^2) (hq : q ≠ 0)
    (clock : q^2*t = q^2*s + x*d) :
    -s^2+(d-x*s)^2 = -(q*t)^2+(d/q)^2 := by
  have htwo : (q^2*t)^2 = (q^2*s+x*d)^2 := congrArg (· ^ 2) clock
  field_simp
  linear_combination htwo + (d^2 + q^2*s^2) * h

/-- Two lobes of opposite sign, at u-d and u+d, both with
variance w. The three signed moments recover the midpoint and
half-separation without finding the extrema of the smoothed trace. -/
theorem moments (u d w : ℝ) (hd : d ≠ 0) :
    ((u+d)^2+w-((u-d)^2+w))/(4*d) = u ∧
    3*(((u+d)^3+3*(u+d)*w - ((u-d)^3+3*(u-d)*w))/(6*d)-u^2-w) = d^2 := by
  constructor <;> field_simp <;> ring

/-- An outer comparison can vanish although an inner one does not.
The two columns are the responses to the two length perturbations. -/
theorem twoRadii (a b c d : ℝ) (ha : a ≠ 0) (rank : a*d ≠ b*c) :
    -b/a*a+b = 0 ∧ -b/a*c+d ≠ 0 := by
  constructor
  · field_simp
    ring
  · intro e
    apply rank
    field_simp at e
    linarith

set_option maxHeartbeats 2000000 in
/-- Differences of two placement laws. C sees the same six local
reply frequencies. The coefficients are the independent active
calibration after clearing denominators. -/
theorem replies (a b c d e f g : ℝ)
    (mass : a+b+c+d+e+f+g=0)
    (at5 : b=0) (at6 : b+d=0)
    (at9 : 4*a+15*b+2*d+4*f=0)
    (at10 : 2*a+6*b+7*d+2*e+2*f+2*g=0)
    (at13 : 72*a+213*b+22*d+8*e+40*f+8*g=0)
    (at14 : 60*a+63*b+223*d+28*e+28*f+60*g=0) :
    a=0 ∧ b=0 ∧ c=0 ∧ d=0 ∧ e=0 ∧ f=0 ∧ g=0 := by
  refine ⟨?_,at5,?_,?_,?_,?_,?_⟩
  all_goals linarith

/-- The two outer targets at equal radius have different optical
scalar products for any nonzero common contrast in the patch. -/
theorem sameFirst (u : ℝ) (lo : 0<u) (hi : u<1) :
    (1+u/2)/(1-u) < (1+u)/(1-u) := by
  apply (div_lt_div_iff_of_pos_right (by linarith : 0 < 1-u)).mpr
  linarith

assert_no_sorry replies
assert_no_sorry sameFirst
assert_no_sorry scale
assert_no_sorry average
assert_no_sorry interval
assert_no_sorry recenter
assert_no_sorry static
assert_no_sorry moments
assert_no_sorry twoRadii
end ReciprocalSeamV4.InsideSky
