import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

namespace OPH.MamenasVisser.MaterialDoublet

/-- The three charge words are indexed by the occupied (or missing) mark.
    The sum of single-site raises takes the first output from the other two inputs. -/
theorem middle_split (x y z : ℂ) :
    (y + z) / 2 = (x+y+z)/3 - (x - (x+y+z)/3)/2 := by ring

theorem mixed_middle_and_extreme (x y z : ℂ) (h : x+y+z=0) :
    (y+z)/2 = -x/2 ∧ (x+z)/2 = -y/2 ∧ (x+y)/2 = -z/2 ∧ (x+y+z)/2=0 := by
  obtain rfl : z = -(x+y) := by linear_combination h
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ring

theorem symmetric_middle (x : ℂ) : (x+x)/2 = x := by ring

/-- When which-site information survives, equal-mark amplitudes do not add.
    The same result follows after one complete native material-sector read. -/
theorem pinched_strengths (a b c : ℝ) (h : a+b+c=1) :
    (a+b+c)/4 = 1/4 ∧ (2*a+2*b+2*c)/4=1/2 := by
  constructor <;> linarith

/-- The e1 to e1 transfer is the interference between the symmetric and
    mixed contributions. The held quarter-turn is as diagnostic as the half-turn. -/
theorem ordered_fringe (z : ℂ) :
    1/3 - z*((2/3)/2) = (1-z)/3 := by ring

theorem fringe_intensities :
    (((1-1)^2+0^2)/9 : ℝ) = 0 ∧ (((1-0)^2+1^2)/9 : ℝ) = 2/9 ∧
    (((1-(-1))^2+0^2)/9 : ℝ) = 4/9 := by norm_num

end OPH.MamenasVisser.MaterialDoublet

