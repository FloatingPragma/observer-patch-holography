import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A label-space comparison for two separated compact sources. The harmonic
averages follow from the angular bin integration in test_pair_rim.py.
The last theorem explicitly assumes material momentum balance. -/
namespace ReciprocalSeam.PairRim

/-- A local gradient comparison uses only two labels at the same position. -/
theorem gradient {d m n E P a b : ℝ} (different : n ≠ m)
    (first : d^2*a = m*E-P) (second : d^2*b = n*E-P) :
    d^2*((a-b)/(n-m)) = -E := by
  rw [← mul_div_assoc, div_eq_iff (sub_ne_zero.mpr different)]
  linarith only [first, second]

/-- The scalar and first angular moment on a rim determine the overlap
and its oriented response along the line from A to B. -/
theorem moments {R d A B U mean moment : ℝ} (localA : R*U = A)
    (average : d*mean = B) (first : d^2*(3*moment) = R*B) :
    d*(R*U*mean) = A*B ∧ d^2*(3*U*moment) = A*B := by
  constructor
  · rw [localA, mul_left_comm, average]
  · calc
      _ = U*(d^2*(3*moment)) := by ring
      _ = U*(R*B) := by rw [first]
      _ = A*B := by rw [← mul_assoc, mul_comm U R, localA]

/-- Divergence on a harmonic pair with a nonzero component of grad(a.b)
fixes the ratio of the two coefficients in the symmetric bilinear stress. -/
theorem coefficient {x y k : ℝ} (witness : k ≠ 0)
    (conserved : (x+y)*k = 0) : y = -x := by
  linarith only [(mul_eq_zero.mp conserved).resolve_right witness]

/-- One Cartesian component of the traction. The gradient of A on its own
rim is radial. b is the gradient component of B and q its normal projection. -/
theorem traction (x a b n q : ℝ) :
    x*((a*n)*q+b*a) + (-x)*(a*q)*n = x*a*b := by ring

/-- Normalized negative outward flux using the independent B gradient mean. -/
theorem flux {R d A B a b : ℝ} (radial : R^2*a = -A)
    (harmonic : d^2*b = B) : d^2*(-R^2*a*b) = A*B := by
  rw [neg_mul, radial, neg_neg, mul_left_comm, harmonic]

/-- In the calibrated comparison L is length per chart unit, G the coupling
in those units. The impulse law, inertial identification and ruler are premises. -/
theorem release {A B d L V G a : ℝ} (body : 0 < A) (dist : 0 < d)
    (scale : 0 < L) (readout : d^2*V = A*B)
    (balance : L^2*(A*a) = G*V) : a = G*B/(L*d)^2 := by
  apply (eq_div_iff (pow_ne_zero 2 (mul_pos scale dist).ne')).mpr
  apply mul_left_cancel₀ body.ne'
  calc
    _ = d^2*(L^2*(A*a)) := by ring
    _ = d^2*(G*V) := by rw [balance]
    _ = A*(G*B) := by rw [mul_left_comm, readout]; ring

assert_no_sorry gradient
assert_no_sorry moments
assert_no_sorry coefficient
assert_no_sorry traction
assert_no_sorry flux
assert_no_sorry release
end ReciprocalSeam.PairRim
