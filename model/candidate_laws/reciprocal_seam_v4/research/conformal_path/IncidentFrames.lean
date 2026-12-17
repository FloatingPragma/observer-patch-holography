import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite identities for incident histories and calibration by two widths.
The existence of usable readers and the continuum kernels are proved in the paper. -/
namespace ReciprocalSeamV4.IncidentFrames

/-- Local energy test on one real bond. -/
theorem cutoff (a b x y : ℝ) :
    (a*x-b*y)^2 = (a^2*x-b^2*y)*(x-y) + (a-b)^2*x*y := by ring

/-- Integral of the determinant of two piecewise linear correctors on a triangle,
written as the oriented boundary sum. A common factor 1/2 is omitted. -/
theorem boundary (a b c u v w : ℝ) :
    (b-a)*(w-u)-(c-a)*(v-u) =
    (a+b)*(v-u) + (b+c)*(w-v) + (c+a)*(u-w) := by ring

/-- Three outward self readings determine the signed cross term. -/
theorem polarization (a b c x : ℝ) (h : c = a + b + 2*x) :
    (c-a-b)/2 = x := by rw [h]; ring

/-- The two rescaled measurements separate an entry of U and of ZU. -/
theorem two_widths (u p g h : ℝ) (hg : g = u - p) (hh : h = u - p/4) :
    (4*h-g)/3 = u ∧ 4/3*(h-g) = p := by
  rw [hg, hh]
  constructor <;> ring

noncomputable def power (x : ℝ) := Real.exp (-x) * (1+(1-x)^2)

theorem power_deriv (x : ℝ) :
    HasDerivAt power (-Real.exp (-x) * (x-2)^2) x := by
  have a := (hasDerivAt_id' x).neg.exp
  have b := ((((hasDerivAt_id' x).const_sub 1).pow 2).const_add 1)
  convert a.mul b using 1
  simp only [Pi.neg_apply, Pi.pow_apply]
  ring

/-- The squared Frobenius norms together have no stationary point. -/
theorem strict_slope (x : ℝ) :
    -Real.exp (-x) * (x-2)^2 - Real.exp (-(x/4)) * (x/4-2)^2/4 < 0 := by
  have ha := Real.exp_pos (-x)
  have hb := Real.exp_pos (-(x/4))
  by_cases h : x - 2 = 0
  · have hx : x = 2 := by linarith
    rw [hx] at hb ⊢
    linarith
  · have hh := mul_pos ha (sq_pos_of_ne_zero h)
    have hh' := mul_nonneg hb.le (sq_nonneg (x/4-2))
    linarith

/-- Entry of W from the comparisons AC, AD, BC and BD, in A's axes. -/
theorem reference_block (x y a b c d : ℝ) :
    a*b - c*d - ((a-x)*(b-y)-(c-x)*(d-y)) =
      x*(b-d)+(a-c)*y := by ring

/-- The trace contraction determines the component parallel to the base. -/
theorem base_trace (x y a b : ℝ) :
    x^2*(2*x*a) + 2*x*y*(x*b+y*a) + y^2*(2*y*b) =
      2*(x^2+y^2)*(x*a+y*b) := by ring

/-- Applying the reconstructed matrix V to b recovers the first coordinate.
The second follows by exchanging the axes. -/
theorem base_inverse (x y a b z : ℝ) (hz : z = x^2 + y^2) (hp : 0 < z) :
    ((2*x*a-(2*z*(x*a+y*b))/(2*z))*x + (x*b+y*a)*y)/z = a := by
  field_simp
  rw [hz]
  ring

/-- For the two aligned directions the residual is fixed by the mixed trace. -/
theorem two_residuals (p q : ℝ) :
    (1+1-2*p)+(1+1-2*q)=4-2*(p+q) := by ring

/-- Second lag of a fixed rotation versus a frequency mixture.
The normalized real first moment is m and the cosine second moment is q. -/
theorem lag_excess (v m q : ℝ) :
    v*(2*q-1) - v*(2*m^2-1) = 2*v*(q-m^2) := by ring

/-- The dispersion of the phases is visible in the determinant test. -/
theorem phase_spread (a b x y u v : ℝ) (h : x^2+y^2=1) (k : u^2+v^2=1) :
    (a+b)^2-(a*x+b*u)^2-(a*y+b*v)^2 =
      a*b*((x-u)^2+(y-v)^2) := by
  linear_combination -(a^2+a*b)*h - (b^2+a*b)*k

/-- Imaginary part of the two-write difference correlation. -/
theorem clock_sine (x y : ℝ) :
    6*(Real.cos (x-y)-Real.cos (x+y)) = 12*Real.sin x*Real.sin y := by
  rw [Real.cos_sub, Real.cos_add]
  ring

/-- Use the three-width matrix bounds along any one direction.
The exponential is bounded above by 1111 / 100000. -/
theorem low_weight (p lo hi : ℝ)
    (h : 61/1000 ≤ p + (1-p)*(1111/100000))
    (hl : (7408/10000)*lo ≤ 66/1000)
    (hh : hi ≤ 18*(1111/100000)) :
    5/100 < p ∧ 70/100 < 1-lo-hi := by
  constructor <;> linarith

assert_no_sorry low_weight
assert_no_sorry lag_excess
assert_no_sorry phase_spread
assert_no_sorry clock_sine
assert_no_sorry cutoff
assert_no_sorry boundary
assert_no_sorry polarization
assert_no_sorry two_widths
assert_no_sorry power_deriv
assert_no_sorry strict_slope
assert_no_sorry reference_block
assert_no_sorry base_trace
assert_no_sorry base_inverse
assert_no_sorry two_residuals
end ReciprocalSeamV4.IncidentFrames
