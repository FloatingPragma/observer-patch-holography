import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.ParityRate
set_option autoImplicit false

/-- First two unwrapped phases eliminate the bounded oscillator. -/
theorem frequency (w a : ℝ) :
    (3*(2*w+4*a/3)-4*(w+a))/2=w := by ring

theorem held (w a y n : ℝ) :
    n*w+y*((w+a)-w)=n*w+y*a := by ring

/-- Distinct route signs distinguish a stationary change from a free loop.
    x is the coefficient per appointment, y the sampled oscillator. -/
theorem route (x y : ℝ) :
    (5*(x+y)+(x-5*y))/6=x ∧ ((x+y)-(x-5*y))/6=y := by
  constructor <;> ring

theorem noDilation (a b d t : ℝ)
    (diff : a ≠ b) (rotates : d ≠ 0) (left : a+d=t*a) (right : b+d=t*b) :
    False := by
  have h : (t-1)*(a-b)=0 := by linarith
  have u := (mul_eq_zero.mp h).resolve_right (sub_ne_zero.mpr diff)
  have : t=1 := by linarith
  subst t
  exact rotates (by linarith)

/-- Arbitrarily many waits by either arm on this detector give collinear
    responses to the two independent loop drives. -/
theorem rank (p q x y : ℝ) :
    p*x*(-q*y)-(-p*x)*(q*y)=0 := by ring

theorem clipped (x y w e : ℝ)
    (hx : |x| ≤ e) (hy : |y| ≤ e) :
    |(3*(2*w+y)-4*(w+x))/2-w| ≤ 7*e/2 := by
  obtain ⟨a,b⟩ := abs_le.mp hx
  obtain ⟨c,d⟩ := abs_le.mp hy
  apply abs_le.mpr
  constructor <;> linarith

assert_no_sorry frequency
assert_no_sorry held
assert_no_sorry route
assert_no_sorry noDilation
assert_no_sorry rank
assert_no_sorry clipped
end ReciprocalSeam.ParityRate
