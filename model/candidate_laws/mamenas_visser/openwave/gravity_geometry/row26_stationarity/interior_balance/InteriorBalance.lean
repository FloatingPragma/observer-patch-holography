import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import ObserverPatchHolography.EinsteinBranch.DarkSector
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

open scoped BigOperators

namespace MamenasVisser.InteriorBalance

/-- With a known sharp receiving stock, each additional native hop transmits
    with its ordinary gain following a prior mark, and with zero probability
    after a prior miss. -/
theorem relay_extends (p q g v : ℝ) (initial : q = g * (1-p)) :
    (1-q)*0 + q*v = (g*v)*(1-p) := by rw [initial]; ring

/-- Mixing individual address-line experiments converts the sole exterior
    readout into the sum of the independently calibrated interior scores. -/
theorem complete_pulse {ι : Type*} [Fintype ι] (p k g : ι → ℝ) (Z : ℝ)
    (hz : Z ≠ 0) (hg : ∀ i, g i ≠ 0) :
    Z * (∑ i, (k i/g i/Z)*(g i*(1-p i))) = (∑ i, k i) - ∑ i, k i*p i := by
  calc
    _ = ∑ i, Z*((k i/g i/Z)*(g i*(1-p i))) := by rw [Finset.mul_sum]
    _ = ∑ i, (k i-k i*p i) := by
      apply Finset.sum_congr rfl
      intro i _
      field_simp [hg i]
    _ = _ := by rw [Finset.sum_sub_distrib]

/-- Finite entropy-plus-pulse ceiling defect equals relative entropy. -/
theorem regional_ceiling_identity {ι : Type*} [Fintype ι] (p r : ι → ℝ) (gain pulse : ℝ)
    (meter : gain*pulse = (∑ i, -Real.log (r i)) - ∑ i, (-Real.log (r i))*p i) :
    -(∑ i, p i*Real.log (p i)) + gain*pulse =
    (∑ i, -Real.log (r i)) - ∑ i, p i*(Real.log (p i)-Real.log (r i)) := by
  rw [meter]
  simp_rw [mul_sub, Finset.sum_sub_distrib, neg_mul, Finset.sum_neg_distrib]
  simp_rw [mul_comm (Real.log _) _]
  ring

/-- The experimental product register flattens to 72 positive bins, with
    mass twelve in both distributions. No normalization to one is required. -/
theorem relative_score_nonnegative {ι : Type*} [Fintype ι] (p r : ι → ℝ)
    (hp : ∀ i, 0 < p i) (hr : ∀ i, 0 < r i) (hnorm : (∑ i, r i) = ∑ i, p i) :
    0 ≤ ∑ i, p i*(Real.log (p i)-Real.log (r i)) := by
  have term (i : ι) : p i - r i ≤ p i*(Real.log (p i)-Real.log (r i)) := by
    have h := Real.log_le_sub_one_of_pos (div_pos (hr i) (hp i))
    rw [Real.log_div (hr i).ne' (hp i).ne'] at h
    have mul := mul_le_mul_of_nonneg_left h (hp i).le
    have reduce : p i * (r i / p i - 1) = r i - p i := by
      field_simp [(hp i).ne']
    rw [reduce] at mul
    linarith
  have summed := Finset.sum_le_sum (s := Finset.univ) (fun i _ => term i)
  simpa [Finset.sum_sub_distrib, hnorm] using summed

/-- Real symmetric stocks paired against imaginary antisymmetric native
    generators have zero signed spectral mean. -/
theorem antisymmetric_sum {ι : Type*} [Fintype ι] (q : ι → ι → ℝ)
    (hq : ∀ i j, q i j = -q j i) : (∑ i, ∑ j, q i j) = 0 := by
  have h : (∑ i, ∑ j, q i j) = -(∑ i, ∑ j, q i j) := by
    calc
      _ = ∑ i, ∑ j, -q j i := by
        apply Finset.sum_congr rfl
        intro i _
        exact Finset.sum_congr rfl (fun j _ => hq i j)
      _ = -(∑ i, ∑ j, q j i) := by simp
      _ = _ := by rw [Finset.sum_comm]
  linarith

/-- Any address-independent price on the two nonconstant magnitude bands
    makes the three source-contrast readings linearly dependent. -/
theorem two_band_price (a b x₁ x₂ x₃ y₁ y₂ y₃ s₁ s₂ s₃ : ℝ)
    (h₁ : s₁ = a*x₁+b*y₁) (h₂ : s₂ = a*x₂+b*y₂) (h₃ : s₃ = a*x₃+b*y₃) :
    x₁*(y₂*s₃-s₂*y₃)-y₁*(x₂*s₃-s₂*x₃)+s₁*(x₂*y₃-y₂*x₃) = 0 := by
  rw [h₁, h₂, h₃]
  ring

end MamenasVisser.InteriorBalance

assert_no_sorry MamenasVisser.InteriorBalance.relay_extends
assert_no_sorry MamenasVisser.InteriorBalance.complete_pulse
assert_no_sorry MamenasVisser.InteriorBalance.regional_ceiling_identity
assert_no_sorry MamenasVisser.InteriorBalance.relative_score_nonnegative
assert_no_sorry MamenasVisser.InteriorBalance.antisymmetric_sum
assert_no_sorry MamenasVisser.InteriorBalance.two_band_price
assert_no_sorry OPH.EinsteinBranch.Quantitative.small_ball_tensor_bound
assert_no_sorry OPH.EinsteinBranch.inward_acceleration_of_extra_mass
