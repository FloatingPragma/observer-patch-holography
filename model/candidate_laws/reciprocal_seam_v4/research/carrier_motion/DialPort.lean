import Mathlib.Algebra.Ring.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.DialPort

variable {R : Type} [CommRing R]

/-- Unreported crossing sectors cancel in the even contrast. -/
theorem even (p q r s c : R) :
    (p+c*q+c*r+c*c*s) - (p+c*q+r+c*s) - (p+q+c*r+c*s)
       + (p+q+r+s) = (1-c)^2*s := by ring

/-- Only the bilinear coefficient survives the double sign. -/
theorem odd (c a b y : R) :
    (c+a+b+y)-(c+a-b-y)-(c-a+b-y)+(c-a-b+y)=4*y := by ring

/-- One cut sign recovers the whole opposite side mass. -/
theorem crossing (q : R) : 15-(15*(1-q)-q)=16*q := by ring

/-- Determinant of the observed three-axis minor. -/
theorem rank (r : R) :
    (1-(-r)*(-r))-r*(r-(-r)*r)+r*(r*(-r)-r)=1-3*r^2-2*r^3 := by ring

/-- Signed expectation left after the first n home checks. -/
theorem telescope (miss hit : ℕ → R)
    (step : ∀ n, miss n = hit n + miss (n+1))
    (acc : ℕ → R) (start : acc 0 = 0)
    (add : ∀ n, acc (n+1) = acc n + hit n) :
    ∀ n, miss 0 = acc n + miss n := by
  intro n
  induction n with
  | zero => rw [start, zero_add]
  | succ n ih =>
    calc
      miss 0 = acc n + miss n := ih
      _ = acc n + (hit n + miss (n+1)) := congrArg (acc n + ·) (step n)
      _ = acc (n+1) + miss (n+1) := by rw [add, add_assoc]

assert_no_sorry even
assert_no_sorry odd
assert_no_sorry crossing
assert_no_sorry rank
assert_no_sorry telescope

end ReciprocalSeamV4.DialPort
