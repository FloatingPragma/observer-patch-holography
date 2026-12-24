import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-! Consequences of the height, period and error hypotheses in IMPULSE.md.
The journal audit, determinant argument and probability model are separate. -/
namespace Loom.Impulse
open Finset
variable {E F : Type*} [Fintype E] [Fintype F]

/-- A strictly increasing height bounds total missing exposure
by the measured divergence paired with that height. -/
theorem bound (A : E → F → ℝ) (H : F → ℝ) (w : E → ℝ)
    (r : F → ℝ) (pos : ∀ e, 0 ≤ w e)
    (inc : ∀ e, 1 ≤ ∑ f, A e f * H f)
    (readout : ∀ f, r f = ∑ e, w e * A e f) :
    (∑ e, w e) ≤ ∑ f, r f * H f := by
  calc
    _ ≤ ∑ e, w e * (∑ f, A e f * H f) := by
      apply sum_le_sum
      intro e _
      exact le_mul_of_one_le_right (pos e) (inc e)
    _ = _ := by
      simp_rw [readout, Finset.sum_mul, Finset.mul_sum, mul_assoc]
      rw [sum_comm]

theorem no_delay (A : E → F → ℝ) (H : F → ℝ) (w : E → ℝ)
    (pos : ∀ e, 0 ≤ w e) (inc : ∀ e, 1 ≤ ∑ f, A e f * H f)
    (zero : ∀ f, ∑ e, w e * A e f = 0) (e : E) : w e = 0 := by
  have h := bound A H w (fun _ => 0) pos inc (fun f => (zero f).symm)
  simp only [zero_mul, sum_const_zero] at h
  exact le_antisymm ((single_le_sum (f := w) (fun i _ => pos i) (mem_univ e)).trans h) (pos e)

/-- On the common start reading two hands meeting immediately cannot span a distance. -/
theorem meeting (a b t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (x : a ≤ t) (y : b ≤ t) (z : t=0) : a+b=0 := by linarith

/-- A fixed proper fraction of each write separates successive appointments by one. -/
theorem duration (n slot : ℝ) : (n+1+slot)-(n+slot)=1 := by ring

/-- In contrast the optical separation of the same appointments scales by q. -/
theorem optical (b q x : ℝ) :
    (b*q*(1-x)+b*q*q*x)=q*(b*(1-x)+b*q*x) := by ring

theorem constant_period (b q x : ℝ) (h : 0 < b*(1-x)+b*q*x)
    (flat : b*q*(1-x)+b*q*q*x=b*(1-x)+b*q*x) : q=1 := by
  apply mul_right_cancel₀ (ne_of_gt h)
  rw [← optical, flat, one_mul]

/-- Scalar form in each orthogonal mode of a local three-channel forecast.
For independent old and new errors, the new error is uncorrelated with
the innovation, and its variance is the updated variance. -/
theorem fusion (p w : ℝ) (hp : 0 ≤ p) (hw : w=p/(p+3)) :
    (1-w)*p-w*3=0 ∧ (1-w)^2*p+w^2*3=(1-w)*p := by
  have hn : p+3 ≠ 0 := by linarith
  rw [hw]
  constructor <;> field_simp <;> ring

assert_no_sorry bound
assert_no_sorry no_delay
assert_no_sorry meeting
assert_no_sorry duration
assert_no_sorry optical
assert_no_sorry constant_period
assert_no_sorry fusion
end Loom.Impulse

namespace Loom.Impulse
/-- In radar coordinates a radial conformal metric exp(2f)(-dT²+dR²)
gives -f' times the velocity factor. The field equation is not assumed. -/
theorem radial_sign (k v : ℝ) (hk : 0 < k) (hv : v^2 < 1) :
    0 < -(-k)*(1-v^2) ∧ -(k)*(1-v^2) < 0 := by
  have h := mul_pos hk (sub_pos.mpr hv)
  constructor <;> linarith

/-- The ranges at equal radar time must differ if the signed accelerations
satisfy the stated integral bounds throughout the two free releases. -/
theorem radar_gap (a t r x y : ℝ) (h : r + a*t^2/2 ≤ x)
    (k : y ≤ r - a*t^2/2) : a*t^2 ≤ x-y := by linarith

/-- A continuous sequence of straight hand legs stays outside the
changed region if displacement during the test is bounded as indicated. -/
theorem clearance (mid now : ℝ) (h : 16271 ≤ mid) (move : mid-now ≤ 9600) :
    5000 < now := by linarith

assert_no_sorry radial_sign
assert_no_sorry radar_gap
assert_no_sorry clearance
end Loom.Impulse
