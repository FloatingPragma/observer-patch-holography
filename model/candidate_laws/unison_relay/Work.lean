import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# A quiet release at the even contact between homes 2 and 9

The two outer unit gains start at zero, the middle one at s.
The experiment must check those gains, the quiet background, the
matched inputs and the clock interval. The report below contains only
hand indicators and matched data. The field meters can differ.
-/

namespace UnisonRelay
noncomputable section

def work (s : ℝ) := (3 + 2*s) / 12

theorem three_gains (s : ℝ) :
    (1 + ((s+1)^2 - s^2) + 1) / 12 = work s := by
  unfold work
  ring

theorem contrast : work 1 - work (-1) = 1/3 := by
  unfold work
  ring

/-- Hands after the local pulses, with the two oriented link maps. -/
def encounter {H : Type*} (cross : Bool) (forward backward : H → H)
    (left right : H) : H × H :=
  if cross then (backward right, forward left) else (left, right)

/-- At a nonzero gain Reply exchanges on odd totals. Relay exchanges
also on the even meeting. -/
theorem even_meeting {H : Type*} (u v : H → H) (x y : H) :
    encounter false u v x y = (x,y) ∧ encounter true u v x y = (v y,u x) :=
  ⟨rfl, rfl⟩

/-- Let read assign the probability of each complete indicator record
given the pair. All other inputs to this kernel must be held fixed.
No factorization of the joint readout is needed. -/
theorem reply_same_law {H R : Type*} (read : H × H → R → ℝ)
    (up vp um vm : H → H) (x y : H) :
    read (encounter false up vp x y) = read (encounter false um vm x y) := rfl

/-- At least one polarity misses by a sixth for a common payment. -/
theorem error_floor (a : ℝ) :
    1/6 ≤ max |a - work 1| |a - work (-1)| := by
  have hp := le_max_left |a - work 1| |a - work (-1)|
  have hm := le_max_right |a - work 1| |a - work (-1)|
  linarith [contrast, neg_le_abs (a - work 1), le_abs_self (a - work (-1))]

theorem matched {R : Type*} (pay : R → ℝ) (x y : R) (same : x = y) :
    1/6 ≤ max |pay x - work 1| |pay y - work (-1)| := by
  rw [same]
  exact error_floor _

/-- The same obstruction holds in mean, even for non-additive
payments on the entire finite report. -/
theorem mean_floor {R : Type*} [Fintype R] (pay p m : R → ℝ)
    (same : p = m) :
    1/6 ≤ max |(∑ r, p r * pay r) - work 1|
              |(∑ r, m r * pay r) - work (-1)| := by
  rw [same]
  exact error_floor _

/-- The forward traveller crosses a link with k equal increments of
the calibrated central phase. A lift from the observed fringe is a
separate hypothesis. This recovers the odd field work in action units,
leaving the identity of any paying reservoir open. -/
theorem phase_work (k s φ : ℝ) (hk : 0 < k)
    (lift : φ = -5*k*s/18) :
    work s - work 0 = -3*φ/(5*k) := by
  rw [lift]
  unfold work
  field_simp
  ring

/-- The angular error bound must be on the same lift in both arms. -/
theorem phase_error (k s φ measured ε : ℝ) (hk : 0 < k)
    (lift : φ = -5*k*s/18) (bound : |measured - φ| ≤ ε) :
    |(-3*measured/(5*k)) - (work s - work 0)| ≤ 3*ε/(5*k) := by
  rw [phase_work k s φ hk lift, ← sub_div, ← mul_sub, abs_div, abs_mul,
    abs_neg, abs_of_pos (show (3 : ℝ) > 0 by norm_num),
    abs_of_pos (show 0 < 5*k by linarith)]
  exact div_le_div_of_nonneg_right (by linarith) (by linarith)

assert_no_sorry three_gains
assert_no_sorry contrast
assert_no_sorry even_meeting
assert_no_sorry reply_same_law
assert_no_sorry error_floor
assert_no_sorry matched
assert_no_sorry mean_floor
assert_no_sorry phase_work
assert_no_sorry phase_error

end
end UnisonRelay
