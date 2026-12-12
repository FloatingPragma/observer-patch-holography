import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! Three voltage combinations at a common wait. Geometry in the annulus
comparison is a separate conditional hypothesis. -/
namespace ReciprocalSeam.ResolutionVolume
set_option autoImplicit false

noncomputable def det (a b c p q r : ℝ) :=
  a*b*c + 2*p*q*r - a*r^2 - b*q^2 - c*p^2

/-- A symmetric update of the two means has rank at most two. -/
theorem rank_two (x y z u v w : ℝ) :
    det (2*x*u) (2*y*v) (2*z*w) (x*v+y*u) (x*w+z*u) (y*w+z*v) = 0 := by
  unfold det
  ring

/-- Opposite signed preparations cancel all quadratic terms. -/
theorem two_signs (a b c p q r i j k l m n t : ℝ)
    (hz : det i j k l m n = 0) :
    det (a+t*i) (b+t*j) (c+t*k) (p+t*l) (q+t*m) (r+t*n) -
    det (a-t*i) (b-t*j) (c-t*k) (p-t*l) (q-t*m) (r-t*n) =
      2*t*(i*(b*c-r^2) + j*(a*c-q^2) + k*(a*b-p^2) +
        2*l*(q*r-c*p) + 2*m*(p*r-b*q) + 2*n*(p*q-a*r)) := by
  unfold det at *
  linear_combination 2*t^3 * hz

/-- Calibrate from two signed determinant differences at the same exposure.
The matched comparison can use another exposure. -/
theorem match_volume (dp dq exposure j k ratio plus minus scale : ℝ)
    (ep : dp = exposure*j) (eq : dq = exposure*k) (he : exposure ≠ 0)
    (calibration : dp = ratio*dq)
    (contrast : plus-minus = scale*(j - ratio*k)) : plus = minus := by
  have hz : exposure*(j-ratio*k) = 0 := by
    rw [ep, eq] at calibration
    linear_combination calibration
  have hc := (mul_eq_zero.mp hz).resolve_left he
  exact sub_eq_zero.mp (by rw [contrast, hc, mul_zero])

/-- Regress the last two readings on the first. -/
theorem residual (s b c p q r : ℝ) (hs : 0 < s) :
    s*((b-p^2/s)*(c-q^2/s) - (r-p*q/s)^2) = det s b c p q r := by
  unfold det
  field_simp
  ring

/-- Equal resolution volumes let the two residual area readings recover
the signed work, given the independently priced aggregate variance. -/
theorem compare (vp vm ap am sp sm t w : ℝ)
    (h : vp = vm) (hp : vp = sp*ap) (hm : vm = sm*am)
    (hs : sp-sm = 4*t*(1032/17)*w) :
    (sp+sm)*(am-ap) = 4*t*(1032/17)*w*(am+ap) := by
  rw [← hs]
  linarith

/-- If F is affine in R squared, the cuts 1,2,4 have vanishing
second divided difference. The same fractional ellipse slopes fail. -/
theorem three_cuts (x y z k : ℝ) (hk : 0 < k)
    (hx : k/73 ≤ x) (hy : y ≤ k/71) (hz : k/73 ≤ z) :
    108*k/300 < 4*x - 5*(8*y) + 64*z := by
  linarith

theorem affine (a b : ℝ) :
    4*(a+b) - 5*(4*a+b) + (16*a+b) = 0 := by ring

assert_no_sorry rank_two
assert_no_sorry two_signs
assert_no_sorry match_volume
assert_no_sorry residual
assert_no_sorry compare
assert_no_sorry three_cuts
assert_no_sorry affine
end ReciprocalSeam.ResolutionVolume
