import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.XRefundFringe

/-- The two path signs condition on the same terminal rung. A retained
work label multiplies the interference by its record overlap. -/
def signs (diagonal cross recordOverlap : ℝ) : ℝ × ℝ :=
  (diagonal + recordOverlap * cross, diagonal - recordOverlap * cross)

theorem copied_distinct_work_erases_fringe (diagonal cross : ℝ) :
    signs diagonal cross 0 = (diagonal, diagonal) := by
  simp [signs]

theorem matching_work_labels_keep_fringe (diagonal cross : ℝ) :
    (signs diagonal cross 1).1 - (signs diagonal cross 1).2 = 2 * cross := by
  simp [signs]
  ring

theorem pooling_path_signs_recovers_terminal_line (diagonal cross record : ℝ) :
    (signs diagonal cross record).1 + (signs diagonal cross record).2 = 2 * diagonal := by
  simp [signs]
  ring

/-- The positive and negative orbital lines have the same pooled
population. Their opposite sine terms can produce opposite selected
line means even though the pooled signed orbital reading is zero. -/
theorem opposite_selected_signed_rungs (equalPopulation sine : ℝ) :
    (signs equalPopulation (-sine) 1).1 - (signs equalPopulation sine 1).1 =
        -((signs equalPopulation (-sine) 1).2 - (signs equalPopulation sine 1).2) := by
  simp [signs]
  ring

/-- A common native hold adds the same unit phase to both amplitudes on
one calibrated line, preserving the joint path and line read. -/
theorem common_native_hold (a b h : ℂ) (unit : star h * h = 1) :
    star (h * a) * (h * b) = star a * b := by
  calc
    star (h * a) * (h * b) = (star h * h) * (star a * b) := by
      rw [star_mul]
      ring
    _ = star a * b := by rw [unit, one_mul]

end OPH.MamenasVisser.XRefundFringe
