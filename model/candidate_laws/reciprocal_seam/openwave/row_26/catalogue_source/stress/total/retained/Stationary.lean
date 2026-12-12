import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional mean and raw moment identities for a static voltage contrast. -/
namespace ReciprocalSeam.StationaryContrast
set_option autoImplicit false

noncomputable def raw (v w m n k : ℝ) := v*w + v*n + w*m + k

theorem matched (a b u v s t p q c d : ℝ) :
    raw a b s t c - raw a b p q d - (raw u v s t c - raw u v p q d) =
      (a-u)*(t-q)+(b-v)*(s-p) := by
  unfold raw
  ring

theorem seam (a u s p c d g : ℝ) (h : s-p = 3*g/2) :
    (raw a a s s c - raw a a p p d - (raw u u s s c - raw u u p p d)) / 36 =
      (a-u)*g/12 := by
  rw [matched, h]
  ring

theorem park (price : ℝ) (h : price = 3/2) :
    ((5+29+30)/408)*price = 4/17 := by rw [h]; ring

theorem gain : (145/249696 : ℝ) * (1020/29) = 25/1224 := by ring

theorem sign (n err : ℝ) (hn : 6 ≤ n)
    (h : -(3367/1000000) ≤ n*err) :
    0 < 145/249696 + err := by
  by_contra h'
  have h'' := mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ n by linarith) (le_of_not_gt h')
  linarith

assert_no_sorry matched
assert_no_sorry seam
assert_no_sorry park
assert_no_sorry gain
assert_no_sorry sign
end ReciprocalSeam.StationaryContrast
