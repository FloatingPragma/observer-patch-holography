import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite inequalities for the repair comparison in Section 18.
The identification of the vacuum and convergence of the observer
correlations are separate analytic hypotheses. -/
namespace ReciprocalSeamV4.RepairComparison

/-- Any proposal of conductance w with w times the series resistance
at most one is controlled by the energy on the path. The x are
successive differences and p are the positive local conductances. -/
theorem path {ι : Type} (s : Finset ι) (p x : ι → ℝ) (w : ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hw : 0 ≤ w)
    (cost : w * (∑ i ∈ s, 1 / p i) ≤ 1) :
    w * (∑ i ∈ s, x i)^2 ≤ ∑ i ∈ s, p i * (x i)^2 := by
  let t := w * ∑ i ∈ s, x i
  have point : ∀ i ∈ s,
      0 ≤ p i * (x i)^2 - 2 * t * x i + t^2 * (1 / p i) := by
    intro i hi
    have pos := hp i hi
    apply (mul_nonneg_iff_of_pos_right pos).mp
    have h : 1 / p i * p i = 1 := div_mul_cancel₀ _ (ne_of_gt pos)
    nlinarith [sq_nonneg (p i * x i - t), congrArg (fun a => t^2 * a) h]
  have all := Finset.sum_nonneg point
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib,
      ← Finset.mul_sum, ← Finset.mul_sum] at all
  have cap := mul_le_mul_of_nonneg_left cost
    (mul_nonneg hw (sq_nonneg (∑ i ∈ s, x i)))
  dsimp [t] at all
  linarith

/-- The comparison only needs a lower bound, in calibrated units. -/
theorem transfer (energy repair variance comparison gap : ℝ)
    (positive : 0 ≤ comparison)
    (mixing : gap * variance ≤ repair)
    (bound : comparison * repair ≤ energy) :
    comparison * gap * variance ≤ energy := by
  rw [mul_assoc]
  exact le_trans (mul_le_mul_of_nonneg_left mixing positive) bound

/-- Unit endpoint conductance misses a bottleneck in the middle.
The three increments are 0,1,0 and the conductances are 1,1/100,1. -/
theorem bottleneck :
    (1:ℚ)/102 ≤ 1/100 ∧ (1:ℚ)/100 < 1 := by norm_num

/-- The optimum of the exponent used in the density comparison,
with r the square root of coupling times incident face count. -/
theorem optimum (r d s : ℝ) (hs : 0 < s) :
    4*d*r ≤ 4*r^2*s + d^2/s := by
  apply (mul_le_mul_iff_left₀ hs).mp
  have h : d^2/s*s = d^2 := div_mul_cancel₀ _ (ne_of_gt hs)
  nlinarith [sq_nonneg (2*r*s-d)]

assert_no_sorry path
assert_no_sorry transfer
assert_no_sorry bottleneck
assert_no_sorry optimum
end ReciprocalSeamV4.RepairComparison
