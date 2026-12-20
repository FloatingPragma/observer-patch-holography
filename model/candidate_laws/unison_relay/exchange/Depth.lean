import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.LinearAlgebra.Span.Basic
import Mathlib.Util.AssertNoSorry

/-!
# A first return from a proposed extra set of modes

x is the write-2 surface force. The quiet preparation and timing in this
model give the write-3 displacement z and the write-4 residual R below.
The measured force, error bound, reciprocal coupling and response law are
inputs. The restoring map ψ can be nonlinear. Passivity is needed only at
the reached displacement. These statements test this model of a return.
-/

namespace UnisonRelay.Depth

open scoped InnerProductSpace

variable {V W : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    [NormedAddCommGroup W] [InnerProductSpace ℝ W]

/-- Reciprocity converts the restoring response into a signed prediction
for the component of the return along the measured force. -/
theorem projected_return {x R : V} {z : W} {m : ℝ}
    (B : W → V) (Bt : V → W) (ψ : W → W)
    (reciprocal : ∀ w, ⟪x, B w⟫_ℝ = ⟪Bt x, w⟫_ℝ)
    (quiet : z = -(Bt x)) (response : R = -(B (ψ z)))
    (passive : m * ‖z‖ ^ 2 ≤ ⟪z, ψ z⟫_ℝ) :
    m * ‖Bt x‖ ^ 2 ≤ ⟪x, R⟫_ℝ := by
  rw [response, inner_neg_right, reciprocal]
  simpa only [quiet, norm_neg, inner_neg_left] using passive

/-- A norm allowance on the residual bounds the squared coupling times
the restoring coefficient. This needs no linearity of ψ. -/
theorem residual_bound {x R : V} {z : W} {m ε : ℝ}
    (B : W → V) (Bt : V → W) (ψ : W → W)
    (reciprocal : ∀ w, ⟪x, B w⟫_ℝ = ⟪Bt x, w⟫_ℝ)
    (quiet : z = -(Bt x)) (response : R = -(B (ψ z)))
    (passive : m * ‖z‖ ^ 2 ≤ ⟪z, ψ z⟫_ℝ) (measured : ‖R‖ ≤ ε) :
    m * ‖Bt x‖ ^ 2 ≤ ‖x‖ * ε := by
  exact (projected_return B Bt ψ reciprocal quiet response passive).trans
    ((real_inner_le_norm x R).trans (mul_le_mul_of_nonneg_left measured (norm_nonneg x)))

/-- An exact null excludes coupling of the tested force for strictly
positive m. A noisy null must use the quantitative bound instead. -/
theorem exact_null {x R : V} {z : W} {m : ℝ}
    (B : W → V) (Bt : V → W) (ψ : W → W)
    (reciprocal : ∀ w, ⟪x, B w⟫_ℝ = ⟪Bt x, w⟫_ℝ)
    (quiet : z = -(Bt x)) (response : R = -(B (ψ z)))
    (passive : m * ‖z‖ ^ 2 ≤ ⟪z, ψ z⟫_ℝ) (positive : 0 < m) (zero : R = 0) :
    Bt x = 0 := by
  have bound := projected_return B Bt ψ reciprocal quiet response passive
  rw [zero, inner_zero_right] at bound
  by_contra ne
  exact (mul_pos positive (sq_pos_of_pos (norm_pos_iff.mpr ne))).not_ge bound

/-- If the same linear coupling vanishes on the tested inputs, it
vanishes on their span. No statement follows on untested directions. -/
theorem null_on_span (Bt : V →ₗ[ℝ] W) {tested : Set V}
    (zero : ∀ x ∈ tested, Bt x = 0) {y : V} (hy : y ∈ Submodule.span ℝ tested) :
    Bt y = 0 := by
  induction hy using Submodule.span_induction with
  | mem x hx => exact zero x hx
  | zero => exact map_zero Bt
  | add a b _ _ ha hb => rw [map_add, ha, hb, add_zero]
  | smul r a _ ha => rw [map_smul, ha, smul_zero]

/-- Numerical extension to a specified linear combination. Large
coefficients can amplify error even if each tested return is small. -/
theorem mixture_bound {I : Type*} (s : Finset I) (Bt : V →ₗ[ℝ] W)
    (x : I → V) (c ε : I → ℝ) {m : ℝ} (positive : 0 < m)
    (bounds : ∀ i ∈ s, m * ‖Bt (x i)‖ ^ 2 ≤ ‖x i‖ * ε i) :
    ‖Bt (∑ i ∈ s, c i • x i)‖ ≤
      ∑ i ∈ s, |c i| * Real.sqrt (‖x i‖ * ε i / m) := by
  rw [map_sum]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum ?_)
  intro i hi
  rw [map_smul, norm_smul, Real.norm_eq_abs]
  apply mul_le_mul_of_nonneg_left _ (abs_nonneg _)
  apply Real.le_sqrt_of_sq_le
  rw [le_div_iff₀ positive, mul_comm]
  exact bounds i hi

assert_no_sorry projected_return
assert_no_sorry residual_bound
assert_no_sorry exact_null
assert_no_sorry null_on_span
assert_no_sorry mixture_bound

end UnisonRelay.Depth
