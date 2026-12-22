import Mathlib

namespace OPH.MamenasVisser.FrameReadout

open scoped RealInnerProductSpace BigOperators

/-- Finite averaging over the hidden chart is invariant under reindexing the chart. -/
theorem rechart {ι : Type*} [Fintype ι] (g : Equiv.Perm ι) (f : ι → ℝ) :
    (∑ i, f (g i)) = ∑ i, f i := Equiv.sum_comp g f

/-- Apply to the self-adjoint density operators of the uniformly recharted
    k-copy preparations in their real Hilbert–Schmidt space. Equal Gram
    columns give the very same ensemble, including for every detector effect. -/
theorem gram_identical {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (x y : E) (h : inner ℝ x x + inner ℝ y y = 2 * inner ℝ x y) : x = y := by
  apply sub_eq_zero.mp
  apply (inner_self_eq_zero (𝕜 := ℝ)).mp
  rw [inner_sub_left, inner_sub_right, inner_sub_right]
  linarith [real_inner_comm x y]

/-- Resolved calibration and held intervals separate two named signatures. -/
theorem disjoint_response (a b e x : ℝ) (ha : |x-a| ≤ e) (h : 2*e < |a-b|) :
    ¬ |x-b| ≤ e := by
  intro hb
  have bound : |a-b| ≤ |a-x| + |x-b| := abs_sub_le a x b
  rw [abs_sub_comm a x] at bound
  linarith

end OPH.MamenasVisser.FrameReadout

