import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RimRadar

/-- If area per squared radius decreases, summing positive shell
contributions preserves the lower bound on enclosed volume. -/
theorem shell_add (x y z a v w : ℝ)
    (h : a * (y^3-x^3) ≤ v) (k : a * (z^3-y^3) ≤ w) :
    a * (z^3-x^3) ≤ v+w := by linarith

theorem contour (A r V L B : ℝ) (hA : B ≤ A) (hB : 0 < B)
    (hr : 0 ≤ r) (small : 3*V < L*B) (survey : r*A ≤ 3*V) :
    r < L := by
  apply lt_of_mul_lt_mul_right _ hB.le
  exact lt_of_le_of_lt ((mul_le_mul_of_nonneg_left hA hr).trans survey) small

/-- Of m visible seats, colour and lower may occupy distinct seats,
one may be hidden, or both may be hidden when there are two interior seats. -/
theorem seats (m : ℕ) : m*(m-1)+m+m = m*(m+1) := by
  cases m with
  | zero => rfl
  | succ n =>
    rw [Nat.succ_sub_one]
    ring

theorem expectation (q p0 p1 p2 : ℝ) (s : p0+p1+p2=1) :
    p0*q+p1*q+p2*q=q := by rw [← add_mul, ← add_mul, s, one_mul]

theorem unused (s0 s1 q C d0 d1 : ℝ)
    (ref : C-(s0+q) ≤ d0) (bound : s1+q ≤ C+d1) :
    s1-s0 ≤ d0+d1 := by linarith

assert_no_sorry shell_add
assert_no_sorry contour
assert_no_sorry seats
assert_no_sorry expectation
assert_no_sorry unused

end ReciprocalSeamV4.RimRadar
