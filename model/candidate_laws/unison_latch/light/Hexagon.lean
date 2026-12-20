import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! An obstruction to direct Euclidean timing in any finite spatial dimension.
No angular data and no regularity of the placement are used. -/

namespace UnisonLatch.Hexagon
open scoped BigOperators

noncomputable section

def dist2 {n : ℕ} (a b : Fin n → ℝ) : ℝ := ∑ i, (a i - b i)^2

theorem coordinate (a b c d e f : ℝ) :
    (a-d)^2 + (b-e)^2 + (c-f)^2 ≤
      2*((a-b)^2 + (b-c)^2 + (c-d)^2 + (d-e)^2 + (e-f)^2 + (f-a)^2) := by
  linarith only [sq_nonneg (a-b+d-e), sq_nonneg (b-c+e-f),
    sq_nonneg (c-d+f-a), sq_nonneg (a-d-b+e+c-f)]

theorem sum_bound {n : ℕ} (a b c d e f : Fin n → ℝ) :
    dist2 a d + dist2 b e + dist2 c f ≤
    2*(dist2 a b + dist2 b c + dist2 c d + dist2 d e + dist2 e f + dist2 f a) := by
  unfold dist2
  simp only [← Finset.sum_add_distrib, Finset.mul_sum]
  exact Finset.sum_le_sum fun i _ => coordinate (a i) (b i) (c i) (d i) (e i) (f i)

theorem no_flat {n : ℕ} {a b c d e f : Fin n → ℝ}
    (ab : dist2 a b ≤ 1) (bc : dist2 b c ≤ 1) (cd : dist2 c d ≤ 1)
    (de : dist2 d e ≤ 1) (ef : dist2 e f ≤ 1) (fa : dist2 f a ≤ 1)
    (ad : 4 < dist2 a d) (be : 4 < dist2 b e) (cf : 4 < dist2 c f) : False := by
  linarith [sum_bound a b c d e f]

theorem offsets (x y D : ℝ)
    (h₁ : D ≤ 1+x-y) (h₂ : D ≤ 1+y-x) : D ≤ 1 := by linarith

theorem late (x y D : ℝ)
    (h₁ : 2+x-y < D) (h₂ : 2+y-x < D) : 2 < D := by linarith

assert_no_sorry coordinate
assert_no_sorry sum_bound
assert_no_sorry no_flat
assert_no_sorry offsets
assert_no_sorry late

end
end UnisonLatch.Hexagon
