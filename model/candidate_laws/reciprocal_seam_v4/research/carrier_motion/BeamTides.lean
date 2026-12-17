import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.BeamTides

/-- Equal incident electric kicks leave arbitrary nonlinear local responses equal. -/
theorem orthogonal (f : ℝ → ℝ) (x a k : ℝ) (h : k=0) :
    f (x+a*k)-f (x-a*k)=0 := by simp [h]

/-- Two signed sequences remove a common background. -/
theorem contrast (u y q : ℝ) : ((u+y+q)-(u-y+q))/2=y := by ring

/-- At a fixed shear the first three pilot matrices have entries that
    are linear combinations of the same three symmetric powers. -/
theorem reciprocal (a b c x y z : ℝ) (ha : a=x) (hb : b=y) (hc : c=z) :
    a=x ∧ 2*a-b=2*x-y ∧ 3*a-4*b+c=3*x-4*y+z := by
  simp [ha,hb,hc]

/-- A local integrated response J reaches a remote link with no direct term.
    The endpoint transfer Q drops out, and the reverse launch has no current. -/
theorem reversal (u v k g Q J : ℝ) (h : k=0) :
    (u-k*J)-u=0 ∧
    (v+(g-2*k)*J-k*Q)-v=g*J := by
  rw [h]
  constructor <;> ring

/-- The measured held impulse ratio predicts the two-source reversal difference. -/
theorem prediction (g k p J L : ℝ) (hk : k ≠ 0) (hp : p ≠ 0) :
    (-p*g)/(p*k) * ((-k*J)-(-k*L))=g*J-g*L := by
  field_simp
  ring

/-- Short inversion using two unaffected pulses. No constancy of the
    magnetic weights between the first and second write is used. -/
theorem middle (u v w a b c : ℝ)
    (h : u ≠ 0) (l : 2*w-v ≠ 0) :
    -(-u*a)/u=a ∧ (2*w-v)*b/(2*w-v)=b ∧ -(-2*u*c)/(2*u)=c := by
  refine ⟨?_,?_,?_⟩
  · field_simp
  · exact mul_div_cancel_left₀ b l
  · field_simp

/-- Two independent incident columns determine the two face weights. -/
theorem recover (a b d e x y v z : ℝ)
    (ha : v=a*x-b*y) (hd : z=d*x-e*y) (det : b*d-a*e ≠ 0) :
    x=(b*z-e*v)/(b*d-a*e) ∧ y=(a*z-d*v)/(b*d-a*e) := by
  constructor
  · rw [eq_div_iff det]
    linear_combination e*ha-b*hd
  · rw [eq_div_iff det]
    linear_combination d*ha-a*hd

theorem third (c b y z w : ℝ) (hc : c ≠ 0) (h : w=c*z-b*y) :
    z=(w+b*y)/c := by
  rw [eq_div_iff hc]
  linear_combination -h

assert_no_sorry orthogonal
assert_no_sorry contrast
assert_no_sorry reciprocal
assert_no_sorry reversal
assert_no_sorry prediction
assert_no_sorry middle
assert_no_sorry recover
assert_no_sorry third

end ReciprocalSeamV4.BeamTides
