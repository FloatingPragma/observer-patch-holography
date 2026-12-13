import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry
namespace ReciprocalSeam.Six
set_option autoImplicit false

/-- Even with different fixed offsets the same interval change
forces equal baseline lengths for any common rescaling. -/
theorem common (a b r t s : ℝ)
    (hi : a+r=1) (hj : a+s*r=2)
    (ki : b+t=1) (kj : b+s*t=2) : r=t := by
  have p : (s-1)*r=1 := by linarith
  have q : (s-1)*t=1 := by linarith
  have zero : s-1 ≠ 0 := by
    intro h
    rw [h, zero_mul] at p
    linarith
  exact mul_left_cancel₀ zero (p.trans q.symm)

/-- The two probability vectors in an affine dependence have combined
squared norm at least 2/3 by Cauchy on at most six nonzero entries. -/
theorem spread (lower upper across within singles : ℝ)
    (h : across=within) (l : lower ≤ across) (p : 0 ≤ upper)
    (u : within ≤ (1-singles/2)*upper) (c : 2/3 ≤ singles) :
    3*lower ≤ 2*upper := by
  nlinarith [mul_nonneg p (sub_nonneg.mpr c)]

assert_no_sorry common
assert_no_sorry spread
end ReciprocalSeam.Six
