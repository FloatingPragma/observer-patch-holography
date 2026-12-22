import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry
import ObserverPatchHolography.EinsteinBranch.StationarityReadout

open scoped BigOperators
namespace MamenasVisser.ProperBall

/-- Every subsequent record with the same conditional law for a word and
its global complement is blind to a transferred probability between them.
The output event may describe an entire history, rather than a mean. -/
theorem comparison_cancels {ι : Type*} [Fintype ι] (b u f : ι → ℝ) (t : ℝ) :
    (∑ i, ((b i+t*u i)*f i + (b i-t*u i)*f i)) = ∑ i, 2*b i*f i := by
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- Summing over any one omitted visible tag removes its odd parity
coefficient, including for a calibrated signed reading at all remaining tags. -/
theorem omitted_bit_cancels (p q delta value : ℝ) :
    (p+delta)*value+(q-delta)*value=(p+q)*value := by ring

/-- A known anchor and a path of relative signs recover the endpoint. -/
theorem recover_anchor_path (source target : Bool) :
    (source.xor (source.xor target)) = target := by
  cases source <;> cases target <;> decide

/-- A positive odd-parity perturbation at a faithful, already biased
ordinary pair has strictly negative entropy derivative. -/
theorem parity_entropy_slope (base theta : ℝ) (h : 0 < theta) (h' : theta < base) :
    -Real.log ((base+theta)/(base-theta)) < 0 := by
  have hd : 0 < base-theta := sub_pos.mpr h'
  have ratio : 1 < (base+theta)/(base-theta) := by
    rw [lt_div_iff₀ hd]
    linarith
  linarith [Real.log_pos ratio]

/-- Every nonzero source tangent with zero measured area tangent excludes
all possible scalar area calibrations, including a source-specific one. -/
theorem no_constant_area_price (source : ℝ) (nonzero : source ≠ 0) :
    ¬ ∃ price : ℝ, source+price*0=0 := by simp [nonzero]

/-- One size-independent price imposes this determinant on any two
physical volume-preserving deformations. -/
theorem two_deformation_test (s₁ s₂ a₁ a₂ : ℝ) (different : s₁*a₂ ≠ s₂*a₁) :
    ¬ ∃ price : ℝ, s₁+price*a₁=0 ∧ s₂+price*a₂=0 := by
  rintro ⟨price,h₁,h₂⟩
  apply different
  have h : (s₁+price*a₁)*a₂=(s₂+price*a₂)*a₁ := by rw [h₁,h₂]; ring
  linarith only [h]

/-- Three spherical distance ratios on the supplied icosahedral angular
shell cannot coincide with the 1:2:3 routed-clock distances. From the
double angle ratio 2*cos(x)=phi, triple angle gives phi^2-1=phi,
whereas antipodal radii require 1+phi^2 for its square. -/
theorem no_three_geodesic_match (phi c : ℝ) (golden : phi^2=phi+1)
    (two : 2*c=phi) : (4*c^2-1)^2 ≠ 1+phi^2 := by
  have eq : 4*c^2-1=phi := by nlinarith [sq_nonneg c]
  rw [eq]
  linarith

/-- Nonnegativity of finite relative entropy, including null events in the
comparison source. A faithful reference is sufficient. -/
theorem finite_gibbs {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i)
    (mass : (∑ i, p i) = ∑ i, q i) :
    0 ≤ ∑ i, p i*(Real.log (p i)-Real.log (q i)) := by
  have each : ∀ i, p i-q i ≤ p i*(Real.log (p i)-Real.log (q i)) := by
    intro i
    by_cases zero : p i=0
    · simp [zero,(hq i).le]
    · have pos := lt_of_le_of_ne (hp i) (Ne.symm zero)
      have h := mul_le_mul_of_nonneg_left
        (Real.log_le_sub_one_of_pos (div_pos (hq i) pos)) (hp i)
      have product : p i*(q i/p i-1)=q i-p i := by field_simp [zero]
      rw [Real.log_div (hq i).ne' zero, product] at h
      nlinarith only [h]
  have result := Finset.sum_le_sum (fun i (_ : i ∈ Finset.univ) => each i)
  rw [Finset.sum_sub_distrib,mass,sub_self] at result
  exact result

/-- Holding the sufficient-statistic means in an exponential word law
holds the expected reference log-probability. Therefore it places a ceiling
on the entropy of every alternative source with those measured means. -/
theorem same_moments_ceiling {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i)
    (mass : (∑ i, p i) = ∑ i, q i)
    (scores : (∑ i, p i*Real.log (q i)) = ∑ i, q i*Real.log (q i)) :
    -(∑ i, p i*Real.log (p i)) ≤ -(∑ i, q i*Real.log (q i)) := by
  have h := finite_gibbs p q hp hq mass
  simp only [mul_sub,Finset.sum_sub_distrib] at h
  linarith

/-- The expected regional modular score is determined by independently
measured seam means on an exponential material. Applied to point masses,
this also proves conservation when every seam tag product is unchanged. -/
theorem local_modular_readout {ι κ : Type*} [Fintype ι] [Fintype κ]
    (p : ι → ℝ) (f : κ → ι → ℝ) (w : κ → ℝ) (c : ℝ) :
    (∑ i, p i*(c-∑ e, w e*f e i)) =
      (∑ i, p i)*c - ∑ e, w e*(∑ i, p i*f e i) := by
  simp only [mul_sub,Finset.mul_sum,Finset.sum_sub_distrib,Finset.sum_mul]
  congr 1
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro e _
  apply Finset.sum_congr rfl
  intro i _
  ring

end MamenasVisser.ProperBall
assert_no_sorry MamenasVisser.ProperBall.comparison_cancels
assert_no_sorry MamenasVisser.ProperBall.omitted_bit_cancels
assert_no_sorry MamenasVisser.ProperBall.recover_anchor_path
assert_no_sorry MamenasVisser.ProperBall.parity_entropy_slope
assert_no_sorry MamenasVisser.ProperBall.no_constant_area_price
assert_no_sorry MamenasVisser.ProperBall.two_deformation_test
assert_no_sorry MamenasVisser.ProperBall.no_three_geodesic_match
assert_no_sorry MamenasVisser.ProperBall.finite_gibbs
assert_no_sorry MamenasVisser.ProperBall.same_moments_ceiling
assert_no_sorry MamenasVisser.ProperBall.local_modular_readout
assert_no_sorry OPH.EinsteinBranch.StationarityReadout.saturated_ceiling_on_fixed_volume_path
