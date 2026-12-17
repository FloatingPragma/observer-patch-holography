import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailOverlap

private theorem drop (a b c x y : ℝ) (h : x ≠ y)
    (hx : a*x^2+b*x+c=0) (hy : a*y^2+b*y+c=0) :
    a*(x+y)+b=0 := by
  have hxy : (x-y)*(a*(x+y)+b)=0 := by linarith
  exact (mul_eq_zero.mp hxy).resolve_left (sub_ne_zero.mpr h)

/-- Three observations determine any quadratic residual. -/
theorem zero (a b c x y z : ℝ) (xy : x ≠ y) (xz : x ≠ z) (yz : y ≠ z)
    (hx : a*x^2+b*x+c=0) (hy : a*y^2+b*y+c=0)
    (hz : a*z^2+b*z+c=0) : a=0 ∧ b=0 ∧ c=0 := by
  have d := drop a b c x y xy hx hy
  have e := drop a b c x z xz hx hz
  have f : a*(y-z)=0 := by linarith
  have g := (mul_eq_zero.mp f).resolve_right (sub_ne_zero.mpr yz)
  rw [g, zero_mul, zero_add] at d
  simp only [g, d, zero_mul, zero_add] at hx
  exact ⟨g,d,hx⟩

/-- At one nonzero shifted time t, three distinct denominators force
    the constant and quadratic terms of the remote clock to vanish. -/
theorem remote (a b c w t x y z : ℝ) (ht : t ≠ 0)
    (xy : x ≠ y) (xz : x ≠ z) (yz : y ≠ z)
    (hx : a*x^2+b*t*x+c*t^2=w*x)
    (hy : a*y^2+b*t*y+c*t^2=w*y)
    (hz : a*z^2+b*t*z+c*t^2=w*z) : a=0 ∧ b*t=w ∧ c=0 := by
  obtain ⟨h,k,j⟩ := zero a (b*t-w) (c*t^2) x y z xy xz yz
    (by linarith) (by linarith) (by linarith)
  exact ⟨h,sub_eq_zero.mp k,(mul_eq_zero.mp j).resolve_right (pow_ne_zero _ ht)⟩

/-- The two remaining epochs force agreement in the entire clock class.
    Absorb the proper unit conversion in the local coefficients. -/
theorem localClock (a b c d x y z : ℝ) (xy : x ≠ y) (xz : x ≠ z) (yz : y ≠ z)
    (hx : a+b*x+c*x^2=d*x) (hy : a+b*y+c*y^2=d*y)
    (hz : a+b*z+c*z^2=d*z) : a=0 ∧ b=d ∧ c=0 := by
  obtain ⟨h,k,j⟩ := zero c (b-d) a x y z xy xz yz
    (by linarith) (by linarith) (by linarith)
  exact ⟨j,sub_eq_zero.mp k,h⟩

assert_no_sorry zero
assert_no_sorry remote
assert_no_sorry localClock

end ReciprocalSeamV4.RailOverlap
