import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailBranch

/-- After normalizing the endpoints to 0 and 1, the split fixes the
    remaining projective parameter. -/
theorem split (x y z r : ℝ)
    (h : z*(y-x)=r*(1-z)*(1-y)) :
    z*(r-x+(1-r)*y)=r*(1-y) := by linarith

/-- A second interior position is a prediction from the cross ratio. -/
theorem held (a b D : ℝ) (h : b*(1-a)=D*a*(1-b)) :
    b*(1+(D-1)*a)=D*a := by linarith

theorem branch (x z c : ℝ) (h : z*(1+c)=1+c*x) :
    c*(z-x)=1-z := by linarith

theorem expansion (x z c : ℝ) (h : z*(1+c)=1+c*x) :
    (1-c)*(1-x)=(1+c)*(2*z-1-x) := by linarith

theorem halfline (x z c : ℝ) (hx : x<1) (hc : 0 ≤ c)
    (h : z*(1+c)=1+c*x) : z=1 ↔ c=0 := by
  constructor
  · intro he
    have heq : c*(1-x)=0 := by rw [he] at h; linarith
    exact (mul_eq_zero.mp heq).resolve_right (ne_of_gt (sub_pos.mpr hx))
  · intro he
    have h0 : 0<1+c := by linarith
    apply mul_right_cancel₀ (ne_of_gt h0)
    rw [he] at h ⊢
    linarith

/-- Endpoint gain calibration removes the current gain ratio. -/
theorem gain (a b p q u v w : ℝ) (ha : p*a^2=u*v) (hb : q*b^2=v*w) :
    p*a^2*w=q*b^2*u := by
  rw [ha,hb]
  ring

/-- Lower bound for the common denominator of an exact sweep transfer. -/
theorem farey (p q : ℤ) (lo : 3*q<17*p) (hi : 28*p<5*q) :
    8 ≤ p ∧ 45 ≤ q := by
  have a : 3*q+1≤17*p := by omega
  have b : 28*p+1≤5*q := by omega
  constructor <;> linarith

assert_no_sorry split
assert_no_sorry held
assert_no_sorry branch
assert_no_sorry expansion
assert_no_sorry halfline
assert_no_sorry gain
assert_no_sorry farey
end ReciprocalSeamV4.RailBranch
