import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import ObserverPatchHolography.EinsteinBranch.DarkSector
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Util.AssertNoSorry

open scoped BigOperators

namespace MVSpatialStationarity

/-- At a fixed public history, only the separator enters the exterior factors. -/
theorem exterior_marginal {I B Y : Type*} (ys : Finset Y) (rim : I → B)
    (inside : I → ℝ) (outside : B → Y → ℝ) (i : I) :
    (∑ y ∈ ys, inside i * outside (rim i) y) =
      inside i * ∑ y ∈ ys, outside (rim i) y := by
  rw [Finset.mul_sum]

/-- Finite entropy and exterior log-evidence on the positive support of a word. -/
theorem word_separator_balance {ι : Type*} (s : Finset ι)
    (v inside boundary ref : ι → ℝ) (Z : ℝ) (hz : 0 < Z)
    (hinside : ∀ i ∈ s, 0 < inside i) (hbound : ∀ i ∈ s, 0 < boundary i)
    (hsource : ∀ i ∈ s, ref i = inside i * boundary i / Z)
    (hvol : ∑ i ∈ s, v i = 0) :
    (∑ i ∈ s, v i * (-Real.log (ref i))) + (∑ i ∈ s, v i * Real.log (inside i)) +
      (∑ i ∈ s, v i * Real.log (boundary i)) = 0 := by
  calc
    _ = ∑ i ∈ s, v i * (-Real.log (ref i) + Real.log (inside i) + Real.log (boundary i)) := by
      simp only [mul_add, Finset.sum_add_distrib]
    _ = ∑ i ∈ s, v i * Real.log Z := by
      apply Finset.sum_congr rfl
      intro i hi
      rw [hsource i hi, Real.log_div (mul_ne_zero (hinside i hi).ne' (hbound i hi).ne') hz.ne',
          Real.log_mul (hinside i hi).ne' (hbound i hi).ne']
      ring
    _ = 0 := by rw [← Finset.sum_mul, hvol, zero_mul]

/-- A four-cell transfer preserves every one-edge interior score. -/
theorem square_preserves_edge_scores (a₀ a₁ b₀ b₁ : ℝ) :
    -(a₀+b₀)/2 + (a₀+b₁)/2 + (a₁+b₀)/2 - (a₁+b₁)/2 = 0 := by ring

theorem all_positive_bulk :
    Real.log (1/2:ℝ) - Real.log (5/12:ℝ) = Real.log (6/5:ℝ) := by
  rw [← Real.log_div (by norm_num) (by norm_num)]
  congr 1
  norm_num

/-- The full-history bulk score and the separately readable exterior information
    have opposite derivatives when the pre-exterior conditional entropy is fixed.
    Sum over the positive joint support of (interior record, inner signs, outer signs).
    The weight d is the full joint tangent, including the change in sign frequencies. -/
theorem all_history_exterior_balance {ι : Type*} (s : Finset ι)
    (d before after exterior pooled : ι → ℝ)
    (hb : ∀ i ∈ s, 0 < before i) (he : ∀ i ∈ s, 0 < exterior i)
    (hp : ∀ i ∈ s, 0 < pooled i)
    (hBayes : ∀ i ∈ s, after i = before i * (exterior i / pooled i))
    (hfixed : ∑ i ∈ s, d i * (-Real.log (before i)) = 0) :
    (∑ i ∈ s, d i * (-Real.log (after i))) +
      (∑ i ∈ s, d i * Real.log (exterior i / pooled i)) = 0 := by
  rw [← Finset.sum_add_distrib, ← hfixed]
  apply Finset.sum_congr rfl
  intro i hi
  rw [hBayes i hi, Real.log_mul (hb i hi).ne' (div_pos (he i hi) (hp i hi)).ne']
  ring

assert_no_sorry exterior_marginal
assert_no_sorry word_separator_balance
assert_no_sorry square_preserves_edge_scores
assert_no_sorry all_positive_bulk
assert_no_sorry all_history_exterior_balance
assert_no_sorry OPH.EinsteinBranch.Quantitative.small_ball_tensor_bound
assert_no_sorry OPH.EinsteinBranch.inward_acceleration_of_extra_mass

end MVSpatialStationarity
