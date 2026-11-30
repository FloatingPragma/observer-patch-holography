import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.MatchedNativeFlight

/-- Opposite winding readings cancel their translation factors after any
number of repetitions. The standing factor can contain a nonzero orbital phase. -/
theorem opposed_returns (standing clockwise counterclockwise : ℂ)
    (matched : clockwise * counterclockwise = 1) (periods : ℕ) :
    (standing * clockwise)^periods * (standing * counterclockwise)^periods =
      (standing^periods)^2 := by
  calc
    _ = ((standing * standing) * (clockwise * counterclockwise))^periods := by
      rw [← mul_pow]
      congr 1
      ring
    _ = (standing^periods)^2 := by
      rw [matched, mul_one, mul_pow, pow_two]

end OPH.MamenasVisser.MatchedNativeFlight
