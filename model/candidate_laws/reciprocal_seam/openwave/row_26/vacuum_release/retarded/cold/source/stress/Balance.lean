import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite source comparisons in the three uniform sectors.
The spectral reduction, physical clock and angular calibration are separate. -/
namespace ReciprocalSeam.Cold.Balance
noncomputable section
set_option autoImplicit false

/-- The two positive-frequency gaps are a,b. The outer-sector probabilities
of the lowest and highest modes are b/(a+b) and a/(a+b). -/
theorem matched (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    b/a*(b/(a+b)) + (1-b/a) = a/(a+b) ∧
    (a+b)-((1-b/a)*a)=2*b ∧
    2*a*b/(a+b) - b/a*(-2*a*b/(a+b))=2*b := by
  have h : 0 < a+b := add_pos ha hb
  constructor
  · field_simp
    ring
  constructor
  · field_simp
    ring
  · field_simp
    ring

/-- Changes in the two variable diagonal pieces half at the centre
and half at radius one half. The whole signed hop is at radius one half. -/
def profile (center side d p : ℝ) : ℝ := side*d+(center+side)*p/2

theorem sameAddress (center side d : ℝ) : profile center side d 0 = side*d := by
  unfold profile
  ring

theorem sameWork (center side d p : ℝ) (h : d+p=0) (hd : 0<d)
    (hr : side ≤ center) : profile center side d p ≤ 0 := by
  unfold profile
  have a : p = -d := by linarith
  rw [a]
  nlinarith

theorem sameKick (w01 w23 w12 w18 w211 : ℝ)
    (h12 : 0 < w12) (h18 : 0 < w18) (h211 : 0 < w211) :
    w01*0+w23*0 - w12/4 - w18/8 - w211/8 < 0 := by linarith

/-- A shell quotient in chart units. No gravitational constant is input. -/
theorem shell (a b d k : ℝ) (ha : 0<a) (hb : 0<b) :
    b*profile (k*b) (k*(b-1/(4*b))) d 0 -
    a*profile (k*a) (k*(a-1/(4*a))) d 0 = k*(b^2-a^2)*d := by
  rw [sameAddress,sameAddress]
  field_simp
  ring

/-- Two nonzero equal modular gaps cannot run on a common multiple
of two different exposure gaps. -/
theorem gaps (x y a b r : ℝ) (hr : 0 < r) (hab : b < a)
    (hx : x=r*a) (hy : y=r*b) : y < x := by
  rw [hx,hy]
  exact mul_lt_mul_of_pos_left hab hr

assert_no_sorry matched
assert_no_sorry sameAddress
assert_no_sorry sameWork
assert_no_sorry sameKick
assert_no_sorry shell
assert_no_sorry gaps
end
end ReciprocalSeam.Cold.Balance
