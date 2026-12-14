import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The earlier geometric reading x = ηa is held fixed. For positive
entropy slope c, the successor, uniform and same-letter blanks predict
−c, 0 and 2c in those units. The detector slopes are inputs. -/

namespace ReciprocalSeam.LateChoice

def Fits (x c e : ℝ) : Prop :=
  |x - (-c)| ≤ e ∧ |x| ≤ e ∧ |x - 2*c| ≤ e

/-- The two extreme choices alone consume this much combined error. -/
theorem unequal {x c u v : ℝ}
    (successor : |x - (-c)| ≤ u) (same : |x - 2*c| ≤ v) :
    3*c ≤ u+v := by
  linarith only [(abs_le.mp successor).2, (abs_le.mp same).1]

theorem lower {x c e : ℝ} (fit : Fits x c e) : 3*c/2 ≤ e := by
  linarith only [unequal fit.1 fit.2.2]

/-- The unique minimax estimate is halfway between the extreme proxies. -/
theorem sharp {x c : ℝ} (hc : 0 < c) : Fits x c (3*c/2) ↔ x = c/2 := by
  constructor
  · intro fit
    linarith only [(abs_le.mp fit.1).2, (abs_le.mp fit.2.2).1]
  · rintro rfl
    unfold Fits
    simp only [abs_le]
    exact ⟨⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩,
      ⟨by linarith, by linarith⟩⟩

/-- If fixed-volume stationarity holds exactly, the same-letter control
has twice the minimax error. -/
theorem stationary {x c : ℝ} (hc : 0 < c) (balance : c+x = 0) :
    |x - 2*c| = 3*c := by
  rw [abs_of_nonpos (show x - 2*c ≤ 0 by linarith)]
  linarith

assert_no_sorry unequal
assert_no_sorry lower
assert_no_sorry sharp
assert_no_sorry stationary

end ReciprocalSeam.LateChoice
