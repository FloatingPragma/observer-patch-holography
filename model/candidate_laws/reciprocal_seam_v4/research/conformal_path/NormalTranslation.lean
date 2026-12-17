import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite identities for the proposed second and fourth Wick readings.
The patch limit, spacetime smearing, mixing ansatz and independence limit
are separate hypotheses in the construction paper. -/
namespace ReciprocalSeamV4.NormalTranslation

/-- Number of legs in a Gaussian contraction and the two measured gains. -/
theorem calibration (a b k g : ℝ) (ha : a^2 = 2)
    (hb : 3*b^2 = 16*k^2) :
    (a^2 * 2 * g^2 = 4*g^2) ∧
    (b^2 * 24 * g^4 = 128*k^2*g^4) := by
  constructor
  · rw [ha]
    ring
  · calc
      _ = 3*b^2 * (8*g^4) := by ring
      _ = _ := by rw [hb]; ring

/-- The generator has first row (0,1). Differentiating the A,B and
B,B comparisons of the same translated filters determines the other row. -/
theorem generator (a b s c r : ℝ) (ha : 0 < a) (hb : 0 < b)
    (weights : b = s*a) (cross : b + c*a = 0) (same : r*b+b*r=0) :
    c = -s ∧ r = 0 := by
  constructor
  · have h : (c+s)*a=0 := by linarith
    have h' := (mul_eq_zero.mp h).resolve_right ha.ne'
    linarith
  · have h : r*b=0 := by linarith
    exact (mul_eq_zero.mp h).resolve_right hb.ne'

/-- Even before choosing the normal unit, spectral stationarity fixes
the return coefficient once the two readouts are closed under mixing. -/
theorem rate (a b s c k : ℝ) (ha : 0 < a)
    (weights : b = s*a) (cross : k*b+c*a=0) : c = -k*s := by
  rw [weights] at cross
  have h : (c+k*s)*a=0 := by linarith
  have h' := (mul_eq_zero.mp h).resolve_right ha.ne'
  linarith

/-- A rate with a length scale matches one calibration and then fails. -/
theorem scaleControl :
    let curvature := fun s : ℝ => s*((1+s)/2)^2
    curvature 1 = 1 ∧ curvature 4 = 25 := by
  constructor <;> norm_num

/-- The second channel cancels the reflected image for either sign of depth. -/
theorem covariance (a q z w : ℝ) (hq : q ≠ 0) :
    a * Real.cos (q*z) * Real.cos (q*w) +
    (q^2*a) * (Real.sin (q*z)/q) * (Real.sin (q*w)/q)
      = a * Real.cos (q*(z-w)) := by
  rw [mul_sub, Real.cos_sub]
  field_simp

/-- Four-dimensional null dispersion once the second frequency is read. -/
theorem null (x y e q : ℝ) (h : q^2=e^2-x^2-y^2) :
    x^2+y^2+q^2=e^2 := by linarith

/-- A finite sample of translated triples fails the stationary test
whenever the three mixed contractions are all positive. -/
theorem triple (u v w : ℝ) (hu : 0 < u) (hv : 0 < v) (hw : 0 < w) :
    u+v+w ≠ 0 := by linarith

/-- Inferred regularized squared distances from the equal-time correlation
and its zero-separation calibration. -/
theorem recover (d s r : ℝ) (h : r*(s+d)=s) (hr : r ≠ 0) :
    s/r-s=d := by
  field_simp
  linarith

assert_no_sorry calibration
assert_no_sorry generator
assert_no_sorry rate
assert_no_sorry scaleControl
assert_no_sorry covariance
assert_no_sorry null
assert_no_sorry triple
assert_no_sorry recover
end ReciprocalSeamV4.NormalTranslation
