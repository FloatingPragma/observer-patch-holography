import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailStress

/-- Unit contact vectors along BC and CD have product c.
    The dot of either vector with their sum gives a projected step u. -/
theorem longitudinal (u c : ℝ) (hu : 2*u^2=1+c) :
    1+c=(2*u)*u := by linarith

/-- Splitting work between endpoints leaves the centred first moment unchanged. -/
theorem moment (u b k d l p q : ℝ) (h : b+k=p) (i : d+l=q) :
    (2*u-3*u)*b + (2*u-3*u)*k + (4*u-3*u)*d + (4*u-3*u)*l =
      u*(q-p) := by
  rw [← h, ← i]
  ring

/-- Identical circulating responses on the two source links at three dates
    make the control invisible there while shifting the DE launch. -/
theorem independent (s t : ℝ) :
    8+t+(s-t)=8+s ∧ (4*t)/108=t/27 := by constructor <;> ring

/-- Normalizing the observed line by its contrast removes electric detuning. -/
theorem frequency (p1 p2 a c : ℝ)
    (h : p1=a*(1-c)) (k : p2=4*c*p1) :
    4*p1^2=a*(4*p1-p2) := by
  rw [k,h]
  ring

theorem third (p1 p2 p3 c : ℝ)
    (k : p2=4*c*p1) (h : p3=p1*(4*c-1)^2) :
    p1*p3=(p2-p1)^2 := by
  rw [k,h]
  ring

assert_no_sorry longitudinal
assert_no_sorry moment
assert_no_sorry independent
assert_no_sorry frequency
assert_no_sorry third

end ReciprocalSeamV4.RailStress
