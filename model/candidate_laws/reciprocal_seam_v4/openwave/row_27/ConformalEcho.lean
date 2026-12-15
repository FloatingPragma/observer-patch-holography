import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Four readings of the same receiver. Both propagation and the respective
clock hypotheses are supplied. No choice of clock origin or scale is needed. -/

namespace ReciprocalSeam.ConformalEcho

noncomputable def ratio (a b c d : ℝ) := (c-a)*(d-b) / ((b-a)*(d-c))

theorem affine (a b c d offset s : ℝ) (hs : 0 < s) :
    ratio (offset+s*a) (offset+s*b) (offset+s*c) (offset+s*d) = ratio a b c d := by
  unfold ratio
  simp only [add_sub_add_left_eq_sub, ← mul_sub]
  rw [mul_mul_mul_comm s _ s, mul_mul_mul_comm s (b-a) s]
  exact mul_div_mul_left _ _ (mul_pos hs hs).ne'

theorem equally_spaced (a h : ℝ) (hh : 0 < h) :
    ratio a (a+h) (a+2*h) (a+3*h) = 4 := by
  unfold ratio
  apply (div_eq_iff (mul_pos (by linarith : 0 < a+h-a)
    (by linarith : 0 < a+3*h-(a+2*h))).ne').2
  ring

noncomputable def stamp (z : ℝ) := (z-1)/(z+1)

noncomputable def diamond (x r : ℝ) :=
  ratio (stamp x) (stamp (x*r)) (stamp (x*r*r)) (stamp (x*r*r*r))

theorem next {x r : ℝ} (hx : 0 < x) (hr : 1 < r) : stamp x < stamp (x*r) := by
  have hp : 0 < r := by linarith
  unfold stamp
  apply (div_lt_div_iff₀ (by positivity) (by positivity)).2
  nlinarith [mul_pos hx (sub_pos.mpr hr)]

theorem flat {x r : ℝ} (hx : 0 < x) (hr : 1 < r) :
    diamond x r = (1+r)^2/r := by
  have hp : 0 < r := by linarith
  unfold diamond ratio
  apply (div_eq_div_iff (mul_pos (sub_pos.mpr (next hx hr))
    (sub_pos.mpr (next (mul_pos (mul_pos hx hp) hp) hr))).ne' hp.ne').2
  unfold stamp
  field_simp
  ring

theorem distinct {x r : ℝ} (hx : 0 < x) (hr : 1 < r) : 4 < diamond x r := by
  rw [flat hx hr]
  apply (lt_div_iff₀ (by linarith : 0 < r)).2
  nlinarith [sq_pos_of_pos (sub_pos.mpr hr)]

theorem optical {x d : ℝ} (hx : 0 < x) (hd : 0 < d) :
    diamond x (Real.exp (2*d)) = 4 * Real.cosh d ^ 2 := by
  rw [flat hx (Real.one_lt_exp_iff.mpr (by positivity)), Real.cosh_eq, Real.exp_neg,
    two_mul, Real.exp_add]
  have hp := Real.exp_pos d
  field_simp
  ring

theorem four {x : ℝ} (hx : 0 < x) : diamond x 4 = 25/4 := by
  rw [flat hx (by norm_num)]
  norm_num

assert_no_sorry affine
assert_no_sorry equally_spaced
assert_no_sorry next
assert_no_sorry flat
assert_no_sorry distinct
assert_no_sorry optical
assert_no_sorry four

end ReciprocalSeam.ConformalEcho
