import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! What a fixed terminal read of one isolated two-level phase can return.
The signs of the detection result are separate from the orientation of
the phase. -/
namespace ReciprocalSeam.OrderTick
set_option autoImplicit false

/-- The first harmonic recurrence for shifts −1,0,1,2.
c and s are the one-step cosine and sine. -/
theorem four {a b d c s m z p q : ℝ}
    (neg : m=a+b*c-d*s) (zero : z=a+b) (pos : p=a+b*c+d*s)
    (twice : q=a+b*(2*c^2-1)+d*(2*c*s)) :
    q-(1+2*c)*p+(1+2*c)*z-m=0 := by
  rw [neg,zero,pos,twice]
  ring

/-- No strictly positive starting probability can undergo a geometric
step except the identity. This even allows an arbitrary effect and
an unknown first harmonic phase. -/
theorem rigid {m z p q c r : ℝ} (hm : 0<m) (hr : 0<r) (hc : c≤1)
    (a : z=r*m) (b : p=r*z) (d : q=r*p)
    (recurrence : q-(1+2*c)*p+(1+2*c)*z-m=0) : r=1 := by
  rw [d,b,a] at recurrence
  have h : (r-1)*(m*((r-1)^2+2*r*(1-c)))=0 := by linarith
  by_contra bad
  have u : 0 < (r-1)^2 := sq_pos_of_ne_zero (sub_ne_zero.mpr bad)
  have v := mul_nonneg (by linarith : 0 ≤ 2*r) (sub_nonneg.mpr hc)
  exact (mul_pos hm (add_pos_of_pos_of_nonneg u v)).ne'
    ((mul_eq_zero.mp h).resolve_left (sub_ne_zero.mpr bad))

/-- Keeping both outcomes on the same physical clock with a
branch-independent scale would require half the weight on each. -/
theorem both {x y r : ℝ} (full : x+y=1) (left : x=r) (right : y=r) :
    r=1/2 := by linarith

assert_no_sorry four
assert_no_sorry rigid
assert_no_sorry both
end ReciprocalSeam.OrderTick
