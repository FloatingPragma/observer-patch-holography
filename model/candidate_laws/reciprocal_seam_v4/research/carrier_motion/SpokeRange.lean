import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Four labelled stations. A scalar comparison, the Gram bound and the
outer receivers' inversion use different records. The colour transport,
detector calibration, support and measured intervals are hypotheses. -/

namespace ReciprocalSeamV4.SpokeRange

/-- The signed lottery removes the first-arrival gain and reads the
second derivative of a degree-two even visibility, in contact units. -/
theorem calibrated (a b c gain ref mixed : ℝ)
    (unit : a+b+c=1) (positive : 0 < gain)
    (idle : ref=gain) (test : mixed=gain*(4*(a-c)-(a-b+c))/5) :
    9/4 - 15/4*(mixed/ref) = 3/2*(b+4*c) := by
  rw [idle, test, show gain*(4*(a-c)-(a-b+c))/5/gain =
      (4*(a-c)-(a-b+c))/5 by
    rw [div_right_comm, mul_div_cancel_left₀ _ positive.ne']]
  linarith

/-- Balance at a junction with three equal unit steps forces each
outer squared distance to be three. -/
theorem balanced (a b c : ℝ)
    (d : 1+a+b=0) (h : 1+a+c=0) (i : 1+b+c=0) :
    2-2*a=3 ∧ 2-2*b=3 ∧ 2-2*c=3 := by
  constructor
  · linarith
  constructor <;> linarith

theorem cross (d e f : ℝ) (hd : 998/1000 ≤ d ∧ d ≤ 1002/1000)
    (he : 998/1000 ≤ e ∧ e ≤ 1002/1000)
    (hf : 2893/1000 ≤ f ∧ f ≤ 2896/1000) :
    -45/100 ≤ (d+e-f)/2 ∧ (d+e-f)/2 ≤ 0 := by
  constructor <;> linarith

private theorem mixedBound (a x y : ℝ) (h : -45/100 ≤ a ∧ a ≤ 0) :
    -(45/100)*(x^2+y^2) ≤ 2*a*x*y := by
  have lo : 0 ≤ a+45/100 := by linarith
  linarith only [mul_nonneg lo (add_nonneg (sq_nonneg x) (sq_nonneg y)),
    mul_nonpos_of_nonpos_of_nonneg h.2 (sq_nonneg (x-y))]

/-- Every choice in the measured box has a positive Gram form. -/
theorem independent (d h i a b c x y z : ℝ)
    (hd : 998/1000 ≤ d) (hh : 998/1000 ≤ h) (hi : 998/1000 ≤ i)
    (ha : -45/100 ≤ a ∧ a ≤ 0) (hb : -45/100 ≤ b ∧ b ≤ 0)
    (hc : -45/100 ≤ c ∧ c ≤ 0) :
    98/1000*(x^2+y^2+z^2) ≤
      d*x^2+h*y^2+i*z^2+2*a*x*y+2*b*x*z+2*c*y*z := by
  linarith only [mul_le_mul_of_nonneg_right hd (sq_nonneg x),
    mul_le_mul_of_nonneg_right hh (sq_nonneg y),
    mul_le_mul_of_nonneg_right hi (sq_nonneg z),
    mixedBound a x y ha, mixedBound b x z hb, mixedBound c y z hc]

/-- In the symmetric ideal calibration u is the common outer squared
distance and d,h,i are the three measured mean squared ranges. -/
theorem outerReadings (u g x y z d h i : ℝ)
    (unit : g+x+y+z=1) (base : 2*u-3 ≠ 0)
    (left : d=g+u*(y+z)) (middle : h=g+u*(x+z)) (right : i=g+u*(x+y)) :
    (d+h+i-3)/(2*u-3) = x+y+z ∧
    1+(u-1)*(x+y+z)-d=u*x ∧ 1+(u-1)*(x+y+z)-h=u*y ∧
    1+(u-1)*(x+y+z)-i=u*z := by
  refine ⟨(div_eq_iff base).mpr ?_, ?_, ?_, ?_⟩ <;>
    linarith only [unit, left, middle, right]

/-- Three positive intervals cannot collapse the volume of the three
successive mean changes at G, even with independent calibrations. -/
theorem threeVisits (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    (1/4/a)*(1/8/b)*((-3/16)/c) < 0 :=
  mul_neg_of_pos_of_neg (mul_pos (div_pos (by norm_num) ha) (div_pos (by norm_num) hb))
    (div_neg_of_neg_of_pos (by norm_num) hc)

assert_no_sorry calibrated
assert_no_sorry balanced
assert_no_sorry cross
assert_no_sorry independent
assert_no_sorry outerReadings
assert_no_sorry threeVisits

end ReciprocalSeamV4.SpokeRange
