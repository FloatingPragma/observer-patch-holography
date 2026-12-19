import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Compare paired directional mark rates on the two selected axes.
The four inputs are clocked event probabilities conditional on exterior
seat, common to both signs on each axis. -/

namespace Thread.ClockPair

noncomputable def mark (q d favoured other : ℝ) :=
  q * ((1+d)*favoured + (1-d)*other)/4

theorem contrast (q d A B C D : ℝ) :
    mark q d (A+C) (B+D) - mark q d (B+D) (A+C) +
    (mark q d (A+B) (C+D) - mark q d (C+D) (A+B)) = q*d*(A-D) := by
  unfold mark
  ring

theorem measured (q d A B C D : ℝ)
    (hq : 0 < q) (hd : 0 < d) (hA : 1/8 ≤ A) (hD : D = 0) :
    q*d/8 ≤ mark q d (A+C) (B+D) - mark q d (B+D) (A+C) +
    (mark q d (A+B) (C+D) - mark q d (C+D) (A+B)) := by
  rw [contrast, hD, sub_zero]
  linarith [mul_le_mul_of_nonneg_left hA (mul_pos hq hd).le]

assert_no_sorry contrast
assert_no_sorry measured

end Thread.ClockPair
