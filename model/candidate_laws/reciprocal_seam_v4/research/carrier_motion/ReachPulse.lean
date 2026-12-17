import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite identities for two retarded exposures. The impulse and
the optical time calibration enter as hypotheses. The integral over
the two receiver records is evaluated in the accompanying proof. -/
namespace ReciprocalSeamV4.ReachPulse

/-- The same positive gain squared multiplies the two late readings.
The reading at the earlier exposure is positive, ruling out a clipped arm. -/
theorem intercept {u v r g a b : ℝ} (order : u < v) (gain : 0 < g)
    (left : a = g * (u-r)) (right : b = g * (v-r)) :
    0 < b-a ∧ u - (v-u)*a/(b-a) = r := by
  have pos : 0 < b-a := by
    rw [left, right, ← mul_sub, sub_sub_sub_cancel_right]
    exact mul_pos gain (sub_pos.mpr order)
  refine ⟨pos, ?_⟩
  rw [sub_eq_iff_eq_add', ← sub_eq_iff_eq_add, eq_div_iff (ne_of_gt pos)]
  rw [left, right]
  ring

/-- A matched excursion along each arm leaves precisely the third
coordinate of the material comparison. The remaining axial mismatch
would contribute a fourth squared displacement. -/
theorem chart (x y z w : ℝ) :
    ((x-w)^2+(y-z)^2 + ((x+w)^2+(y+z)^2))/2 =
      x^2+y^2+z^2+w^2 := by ring

/-- On a matched pair the gate front gives the signed half separation
once centre and orientation are fixed by the reference comparisons. -/
theorem height (x y z q : ℝ)
    (gate : 2*q = (x^2+(y-z)^2)+(x^2+(y+z)^2)) :
    q-x^2-y^2=z^2 := by linarith

/-- After fixing the coincident response in the convolution class,
the same scale multiplies every squared delay. -/
theorem scale {r s k q : ℝ} (gain : 0 < k)
    (matchTail : k*s = r^2) (unitTail : k*q = 1) :
    s = q*r^2 := by
  apply mul_left_cancel₀ (ne_of_gt gain)
  rw [matchTail, ← mul_assoc, unitTail, one_mul]

/-- A detector triggered by the later reply pays up to twice the
decoded squared time. Equality is attained when one arm is local. -/
theorem wait {a b q : ℝ} (ha : 0 ≤ a) (le : a ≤ b) (range : 2*q=a+b) :
    q ≤ b ∧ b ≤ 2*q ∧ (b=2*q ↔ a=0) ∧ (q=b ↔ a=b) := by
  refine ⟨by linarith, by linarith, ?_, ?_⟩ <;> constructor <;> intro h <;> linarith

/-- Price of rounding two arrival times upward before comparing
their squared sum with the disk gate. -/
theorem bins {x y a b d : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (ha : x ≤ a) (hb : y ≤ b) (ua : a ≤ x+d) (ub : b ≤ y+d) :
    x^2+y^2 ≤ a^2+b^2 ∧
    a^2+b^2 ≤ x^2+y^2 + 2*d*(x+y) + 2*d^2 := by
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr ha) hx, mul_nonneg (sub_nonneg.mpr hb) hy,
      sq_nonneg (a-x), sq_nonneg (b-y)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr ua) (hx.trans ha),
      mul_nonneg (sub_nonneg.mpr ub) (hy.trans hb),
      sq_nonneg (x+d-a),sq_nonneg (y+d-b)]

assert_no_sorry intercept
assert_no_sorry chart
assert_no_sorry height
assert_no_sorry scale
assert_no_sorry wait
assert_no_sorry bins
end ReciprocalSeamV4.ReachPulse
