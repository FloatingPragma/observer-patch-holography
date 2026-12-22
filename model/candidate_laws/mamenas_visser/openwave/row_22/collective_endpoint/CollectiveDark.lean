import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

open scoped BigOperators

namespace OPH.MamenasVisser.CollectiveEndpoint

/-- Both nontrivial cubic references have real part -1/2. For real arms
of arbitrary finite dimension, their absolute dark probability is
(sum ||u||² + ||v||² + <u,v>)/4. This bound is one quarter of
the mean arm acceptance and allows nonunitary returned branches. -/
theorem dark_floor {ι : Type*} [Fintype ι] (u v : ι → ℝ) :
    (∑ i, ((u i)^2 + (v i)^2)) / 8 ≤
    (∑ i, ((u i)^2 + (v i)^2 + u i * v i)) / 4 := by
  have nonnegative : 0 ≤ ∑ i, (u i + v i)^2 :=
    Finset.sum_nonneg (fun i _ => sq_nonneg (u i + v i))
  have identity : (∑ i, (u i + v i)^2) =
      2 * (∑ i, ((u i)^2 + (v i)^2 + u i * v i)) -
        (∑ i, ((u i)^2 + (v i)^2)) := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    ring
  linarith only [nonnegative, identity]

end OPH.MamenasVisser.CollectiveEndpoint
