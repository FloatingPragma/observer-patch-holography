import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalSeam.Row02.StarPair

/-- Squared work coordinates include the square root of the work calibration.
    No dimension or geometry of the residual is assumed. -/
def sq {ι : Type*} [Fintype ι] (a : ι → ℝ) := ∑ i, (a i)^2

theorem variance {ι : Type*} [Fintype ι] (a b c d : ι → ℝ) :
    4*(sq a + sq b + sq c + sq d) -
    (sq (a-b) + sq (a-c) + sq (a-d) + sq (b-c) + sq (b-d) + sq (c-d)) =
    sq (a+b+c+d) := by
  unfold sq
  simp only [← Finset.sum_add_distrib, Finset.mul_sum, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl ?_
  intro i _
  simp only [Pi.sub_apply, Pi.add_apply]
  ring

theorem identify {ι : Type*} [Fintype ι] (a b c d : ι → ℝ) (m : ℝ)
    (floor : 1/12 ≤ m)
    (prices : 4*m + (sq a + sq b + sq c + sq d) = 4*(67/216))
    (distances : sq (a-b) + sq (a-c) + sq (a-d) + sq (b-c) + sq (b-d) + sq (c-d)
      = 16*(49/216)) :
    m = 1/12 := by
  have positive : 0 ≤ sq (a+b+c+d) :=
    Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  linarith [variance a b c d]

end ReciprocalSeam.Row02.StarPair
