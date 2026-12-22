import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry
import ObserverPatchHolography.EinsteinBranch.StationarityReadout

open scoped BigOperators

namespace MamenasVisser.OrdinaryEquilibrium

/-- At a faithful ordinary word distribution, the reference modular score has
the same linear response for all normalized word perturbations with the same
sum of the registered pair comparisons. -/
theorem word_score {ι : Type*} [Fintype ι] (q x : ι → ℝ) (c J : ℝ)
    (normalized : ∑ i, q i = 0) :
    (∑ i, q i * (c - J * x i)) = -J * ∑ i, q i * x i := by
  simp only [mul_sub, Finset.sum_sub_distrib]
  rw [← Finset.sum_mul, normalized, zero_mul, zero_sub, neg_mul, Finset.mul_sum]
  congr 1
  exact Finset.sum_congr rfl (fun i _ => by ring)

/-- The two measured seam classes exhaust the first differential for arbitrary
word variations. Their total displacements need not preserve any symmetry. -/
theorem two_class_balance (s a b v w η μ x y : ℝ)
    (matched : s + η * a = μ * v) (crossing : η * b = μ * w) :
    s * x + η * (a * x + b * y) = μ * (v * x + w * y) := by
  linear_combination x * matched + y * crossing

/-- The measured volume work drops out at fixed volume. -/
theorem fixed_volume_balance (ds da dv η μ : ℝ) (fixed : dv = 0)
    (work : ds + η * da = μ * dv) : ds + η * da = 0 := by
  simpa [fixed] using work

/-- A positive surplus forces a negative area derivative at positive price. -/
theorem area_decreases (ds da η : ℝ) (positive : 0 < η) (surplus : 0 < ds)
    (stationary : ds + η * da = 0) : da < 0 := by
  by_contra! hn
  linarith [mul_nonneg positive.le hn]

/-- A finite fixed-volume ceiling and the relative entropy identity put an
observable lower bound on the area deficit caused by a pair-only source. -/
theorem overlap_area_deficit (ds dk relative da η : ℝ)
    (bulk : ds = dk - relative) (ceiling : ds + η * da ≤ 0) :
    dk - relative ≤ η * (-da) := by linarith

/-- Checking the finite inequality directly is sufficient on a tested pair
of preparations, independent of a numerical estimate of the neighborhood size. -/
theorem finite_contraction (dk relative da η : ℝ) (paid : relative < dk)
    (price : 0 < η) (response : dk - relative ≤ η * (-da)) : da < 0 := by
  by_contra! hn
  linarith [mul_nonpos_of_nonneg_of_nonpos price.le (neg_nonpos.mpr hn)]

end MamenasVisser.OrdinaryEquilibrium

assert_no_sorry MamenasVisser.OrdinaryEquilibrium.word_score
assert_no_sorry MamenasVisser.OrdinaryEquilibrium.two_class_balance
assert_no_sorry MamenasVisser.OrdinaryEquilibrium.fixed_volume_balance
assert_no_sorry MamenasVisser.OrdinaryEquilibrium.area_decreases
assert_no_sorry MamenasVisser.OrdinaryEquilibrium.overlap_area_deficit
assert_no_sorry MamenasVisser.OrdinaryEquilibrium.finite_contraction
assert_no_sorry OPH.EinsteinBranch.StationarityReadout.saturated_ceiling_on_fixed_volume_path

