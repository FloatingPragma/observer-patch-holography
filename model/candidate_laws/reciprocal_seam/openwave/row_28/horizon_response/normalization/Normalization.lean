import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar steps after the three-dimensional Gram rank test.
The record-to-distance and proper-area correspondences are separate. -/
namespace ReciprocalSeam.SkyNormalization
set_option autoImplicit false

/-- The two singular Gram matrices for the sum and difference of the
paired mean directions. Both difference directions have positive norm. -/
theorem single_class {x y s d : ℝ} (hx : 0 < x) (hy : 0 < y)
    (positive : x*y*(s+2*d-4*d^2) = 0)
    (negative : x*y*(s-2*d) = 0) (ne : d < 1) : d = 0 := by
  have h := (mul_pos hx hy).ne'
  have a := (mul_eq_zero.mp positive).resolve_left h
  have b := (mul_eq_zero.mp negative).resolve_left h
  have z : d*(1-d)=0 := by linarith
  exact (mul_eq_zero.mp z).resolve_right (sub_pos.mpr ne).ne'

/-- An extra direction at the same distance from antipodal bearings. -/
theorem port_class {a d : ℝ}
    (one : a = d) (other : -a = d) : d = 0 := by linarith

/-- Cosine rule in the positively curved closed hemisphere, or its
hyperbolic counterpart. Ignore the zero-length root. -/
theorem horizon {q d : ℝ} (rule : q=q^2+(1-q^2)*d)
    (nonzero : q ≠ 1) (zero : d = 0) : q = 0 := by
  rw [zero] at rule
  have h : q*(q-1)=0 := by linarith
  exact (mul_eq_zero.mp h).resolve_right (sub_ne_zero.mpr nonzero)

/-- If one measured geodesic face is one twentieth of the horizon and
has the proper area attributed to its descendants, the total follows. -/
theorem whole_area {A patch cell count : ℝ}
    (share : A = 20*patch) (measure : patch = count*cell) :
    A = (20*count)*cell := by rw [share, measure]; ring

assert_no_sorry single_class
assert_no_sorry port_class
assert_no_sorry horizon
assert_no_sorry whole_area
end ReciprocalSeam.SkyNormalization
