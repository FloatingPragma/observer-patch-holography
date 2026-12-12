import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Finite scalar implications. In NOTE.md W is the local work, m the
matched mean, k = √3, and sa, sb the excess entropies (or slopes).
The displacement and data-processing premises are justified separately.
-/
namespace ReciprocalSeam.Disk.Causal
set_option autoImplicit false

/-- The two raw banks need never be measured on one copy. -/
theorem choose (e b x m W : ℝ)
    (work : 6*W = e+b-x) (mixed : -x ≤ m)
    (electric : e ≤ m) (flux : b ≤ m) : 2*W ≤ m := by linarith

theorem rawRatio (m W v k : ℝ) (choice : 2*W ≤ m)
    (noise : v ≤ k*m) (pos : 0 ≤ W) (rate : 0 ≤ k) :
    2*W*v ≤ k*m^2 := by
  have hm : 0 ≤ m := by linarith
  nlinarith [mul_le_mul_of_nonneg_left noise (show 0 ≤ 2*W by linarith),
    mul_le_mul_of_nonneg_right choice (mul_nonneg rate hm)]

/-- Relative entropy of a shifted Gaussian linear observable. -/
theorem fullRatio (m W v k D : ℝ) (mean : m = 6*W)
    (noise : 4*v ≤ 3*k*m) (gaussian : 2*v*D = m^2)
    (positive : 0 < m) (nonnegative : 0 ≤ D) :
    4*W ≤ k*D := by
  have h : m*(2*m) ≤ m*(3*k*D) := by
    nlinarith [mul_le_mul_of_nonneg_right noise nonnegative]
  have t := le_of_mul_le_mul_left h positive
  linarith

/-- No unknown interior volume u can make a positive nondecreasing
entropy response inverse in radius. q allows error in the intervening survey. -/
theorem twoCuts (a b sa sb ea eb u q floor bound : ℝ)
    (ha : 0 < a) (hb : a < b)
    (inner : a*(sa-ea) = u)
    (outer : b*(sb-eb) = u+q)
    (gain : sa ≤ sb) (lo : floor ≤ sa)
    (left : -bound ≤ ea) (right : eb ≤ bound) :
    (b-a)*floor ≤ (a+b)*bound + q := by
  have pos : 0 ≤ b := by linarith
  nlinarith [mul_le_mul_of_nonneg_left gain pos,
    mul_le_mul_of_nonneg_left lo (sub_nonneg.mpr hb.le),
    mul_le_mul_of_nonneg_left left ha.le,
    mul_le_mul_of_nonneg_left right pos]

/-- With a silent annulus, a positive inner response and a strict
gain force the outer price per volume to be higher than the inner one. -/
theorem price (sa sb ca cb u : ℝ) (inner : sa = ca*u) (outer : sb = cb*u)
    (cost : 0 < ca) (signal : 0 < sa) (gain : sa < sb) : ca < cb := by
  have pos : 0 < u := by
    by_contra! bad
    linarith [mul_nonpos_of_nonneg_of_nonpos cost.le bad]
  exact lt_of_mul_lt_mul_right (by linarith : ca*u < cb*u) pos.le

/-- A time contrast at equal energy cancels the monopole term. -/
theorem age (a b W t u sa sb ta tb : ℝ)
    (a0 : a*sa = a^2*W-t) (b0 : b*sb = b^2*W-t)
    (a1 : a*ta = a^2*W-u) (b1 : b*tb = b^2*W-u) :
    b*(tb-sb)-a*(ta-sa) = 0 := by
  linear_combination b1-b0-a1+a0

assert_no_sorry choose
assert_no_sorry rawRatio
assert_no_sorry fullRatio
assert_no_sorry twoCuts
assert_no_sorry price
assert_no_sorry age
end ReciprocalSeam.Disk.Causal
