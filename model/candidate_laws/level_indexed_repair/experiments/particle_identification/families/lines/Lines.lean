import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/- A finite spectral comparison. Each channel's weight in the measured
rest preparation is nonnegative. Cubic values come from the externally
tested cosine moments. They are not assumed to vanish on the channels. -/
namespace OPH.VisibleLines

/-- An exact zero residual places every positive-weight channel at a root. -/
theorem visible_root {ι : Type*} (channels : Finset ι) (w p : ι → ℝ)
    (hw : ∀ i ∈ channels, 0 ≤ w i)
    (closed : ∑ i ∈ channels, w i * p i ^ 2 = 0)
    {j : ι} (hj : j ∈ channels) (visible : 0 < w j) : p j = 0 := by
  have zero := (Finset.sum_eq_zero_iff_of_nonneg
    (fun i hi => mul_nonneg (hw i hi) (sq_nonneg (p i)))).mp closed j hj
  have sq := (mul_eq_zero.mp zero).resolve_left visible.ne'
  nlinarith

/-- If the squared cubic has a known positive floor outside the accepted
windows, the held residual limits the combined visible weight there. -/
theorem outside_weight {ι : Type*} (channels outside : Finset ι)
    (subset : outside ⊆ channels) (w p : ι → ℝ) (floor ε : ℝ)
    (hw : ∀ i ∈ channels, 0 ≤ w i) (gap : ∀ i ∈ outside, floor ≤ p i ^ 2)
    (held : ∑ i ∈ channels, w i * p i ^ 2 ≤ ε) :
    floor * (∑ i ∈ outside, w i) ≤ ε := by
  rw [Finset.mul_sum]
  calc
    ∑ i ∈ outside, floor * w i ≤ ∑ i ∈ outside, w i * p i ^ 2 := by
      exact Finset.sum_le_sum fun i hi => by
        rw [mul_comm floor]
        exact mul_le_mul_of_nonneg_left (gap i hi) (hw i (subset hi))
    _ ≤ ∑ i ∈ channels, w i * p i ^ 2 := by
      exact Finset.sum_le_sum_of_subset_of_nonneg subset fun i hi _ =>
        mul_nonneg (hw i hi) (sq_nonneg _)
    _ ≤ ε := held

#print axioms visible_root
#print axioms outside_weight
end OPH.VisibleLines
