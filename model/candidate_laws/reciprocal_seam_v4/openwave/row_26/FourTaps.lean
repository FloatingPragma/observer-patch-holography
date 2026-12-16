import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A signed launch, calibrated angular appointments and one lower detector.
No physical units or gravitational dynamics are assumed in the detector theorem. -/
namespace ReciprocalSeam.FourTaps

/-- Two independent copies conditional on the same fair sign. The
single-pair correlations u and v can refer to distinct choices of taps. -/
theorem copies (x y u v : ℝ) :
    (((1 + x*u)/4)*((1 + y*v)/4) + ((1 - x*u)/4)*((1 - y*v)/4))/2 =
    (1 + x*y*(u*v))/16 := by ring

/-- Exact signed cosine integral for a whole bin of width w.
The delay menu fixes both endpoints, including the sign of the displacement. -/
theorem bin {d l h s m w : ℝ}
    (left : d*l = s-m-w/2) (right : d*h = s-m+w/2) :
    d^2*((h^2-l^2)/2) = w*(s-m) := by
  calc
    _ = ((d*h)^2-(d*l)^2)/2 := by ring
    _ = _ := by rw [left, right]; ring

/-- Arbitrary common change of scale of both appointment labels drops out.
a, b are the two integrated moments before the polarity reversal. -/
theorem appointments {a b d s w scale : ℝ}
    (early : d^2*a = w*(s-scale*(15/32)))
    (late : d^2*b = w*(s-scale*(17/32))) :
    d^2*((17*a-15*b)/32) = w*s/16 := by
  linarith only [early, late]

/-- Sum the occupied bins, then let the detector count unweighted returns.
q is the four-sign mean at each stop, x is the supplied bearing projection.
The price comes from independent records of the same prepared source. -/
theorem detector {ι : Type} (I : Finset ι) (a b s q : ι → ℝ)
    {N d x k c E y : ℝ}
    (whole : ∀ j ∈ I, N*d^2*((17*a j-15*b j)/32) = s j/16)
    (price : 2*N*(∑ j ∈ I, q j*s j) = c^2*E)
    (response : y = k*x*(∑ j ∈ I, q j*((17*a j-15*b j)/32))) :
    32*N^2*d^2*y = k*x*c^2*E := by
  have h : 16*N*d^2*(∑ j ∈ I, q j*((17*a j-15*b j)/32)) =
      ∑ j ∈ I, q j*s j := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j hj
    calc
      _ = 16*q j*(N*d^2*((17*a j-15*b j)/32)) := by ring
      _ = q j*s j := by rw [whole j hj]; ring
  rw [response]
  calc
    _ = k*x*(2*N*(16*N*d^2*(∑ j ∈ I, q j*((17*a j-15*b j)/32)))) := by ring
    _ = _ := by rw [h, price]; ring

/-- Last turn at a flat electric price. Baseline-subtracted incoming
occupations vanish at sites 1 and 2. A quadrature current survives. -/
theorem current {l r j p : ℝ}
    (left : l = 0) (right : r = 0) (turn : 2*p = l+r+j) :
    p = j/2 := by linarith only [left, right, turn]

/-- A matched second difference of ensemble position contrasts. -/
theorem onset {a b c : ℝ} (two : a = 0) (three : b = 0) :
    c-2*b+a = c := by rw [two, three]; ring

/-- If the physical release has the same range acceleration after an
independently calibrated conversion, the inverse square transfers.
The calibration and free-release identification are essential hypotheses. -/
theorem physical {N d k c E y G L a : ℝ} (length : 0 < L) (sep : 0 < d)
    (response : 32*N^2*d^2*y = k*c^2*E)
    (gain : k*c^2 ≠ 0)
    (calibration : k*c^2*(L^2*a) = G*(32*N^2*y)) :
    a = G*E/(L*d)^2 := by
  apply (eq_div_iff (pow_ne_zero 2 (mul_pos length sep).ne')).mpr
  apply mul_left_cancel₀ gain
  calc
    _ = d^2*(k*c^2*(L^2*a)) := by ring
    _ = G*(32*N^2*d^2*y) := by rw [calibration]; ring
    _ = _ := by rw [response]; ring

assert_no_sorry copies
assert_no_sorry bin
assert_no_sorry appointments
assert_no_sorry detector
assert_no_sorry current
assert_no_sorry onset
assert_no_sorry physical
end ReciprocalSeam.FourTaps
