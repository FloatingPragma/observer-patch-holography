import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
# Two radii and one pair of weight changes

The 9 → 5 comparison assigns coefficients 1/4 at 11 and −3/4 at 12.
Here u and v are their respective inner weights and u', v' the outer ones.
The coefficients, weights and slopes are inputs to the inequalities.
-/

namespace UnisonLatch.Nested

noncomputable def prediction (u v : ℝ) := (u - 3*v) / 4

/-- The outer gain in an affine weight is larger at the larger coordinate
when the coefficient subtracted there is smaller. -/
theorem affine_order {A A' B B' r11 r12 : ℝ} (coeff : B' ≤ B) (radii : r11 ≤ r12) :
    (A' - B'*r11) - (A - B*r11) ≤ (A' - B'*r12) - (A - B*r12) := by
  linarith [mul_nonneg (sub_nonneg.mpr coeff) (sub_nonneg.mpr radii)]

/-- Recover the sign and minimum size of the drop before using the slopes. -/
theorem drop {u v u' v' : ℝ} (order : u' - u ≤ v' - v) :
    (v' - v)/2 ≤ prediction u v - prediction u' v' := by
  unfold prediction
  linarith

/-- A change in slope can absorb at most its own magnitude of the drop. -/
theorem changing {u v u' v' : ℝ} (s s' : ℝ) (order : u' - u ≤ v' - v) :
    (v' - v)/2 - |s' - s| ≤ |s - prediction u v| + |s' - prediction u' v'| := by
  linarith [drop order, neg_le_abs (s' - s), neg_le_abs (s - prediction u v),
    le_abs_self (s' - prediction u' v')]

theorem unchanged {u v u' v' : ℝ} (s : ℝ) (order : u' - u ≤ v' - v) :
    (v' - v)/2 ≤ |s - prediction u v| + |s - prediction u' v'| := by
  simpa using changing s s order

theorem positive_error {u v u' v' : ℝ} (s : ℝ)
    (rise : 0 < v' - v) (order : u' - u ≤ v' - v) :
    0 < |s - prediction u v| + |s - prediction u' v'| := by
  linarith [unchanged s order]

/-- A separate one-radius comparison with coefficient +3/4 at 12. -/
theorem single {s v : ℝ} (negative : s < 0) (weight : 0 ≤ v) :
    -s ≤ |s - 3*v/4| := by
  rw [abs_of_neg (show s - 3*v/4 < 0 by linarith)]
  linarith

assert_no_sorry affine_order
assert_no_sorry drop
assert_no_sorry changing
assert_no_sorry unchanged
assert_no_sorry positive_error
assert_no_sorry single

end UnisonLatch.Nested
