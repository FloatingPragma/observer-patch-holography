import Thermodynamics.CapFirstLaw

/-!
# Entropy and completion counts on a finite observer record

The observer keeps a label i with reference weight τ i and d i possible
completions. The pair experiment uses β = 0. The three-page experiment
keeps the count k and has one weight per completion within each sector.
Identifying these counts with physical area or volume is a separate premise.
-/

namespace Janus

open OPH.Thermodynamics

variable {ι : Type*}

/-- A common weight per completion in each sector gives an affine score. -/
theorem score_of_completion_weight (τ d k : ι → ℝ) (Z β : ℝ)
    (hZ : 0 < Z) (hd : ∀ i, 0 < d i)
    (h : ∀ i, τ i = d i * Real.exp (-β * k i) / Z) :
    ∀ i, -Real.log (τ i) + Real.log (d i) = Real.log Z + β * k i := by
  intro i
  rw [h i, Real.log_div (mul_pos (hd i) (Real.exp_pos _)).ne' hZ.ne',
    Real.log_mul (hd i).ne' (Real.exp_pos _).ne', Real.log_exp]
  ring

variable [Fintype ι]

private theorem weighted_score (v τ d k : ι → ℝ) (c β : ℝ)
    (h : ∀ i, -Real.log (τ i) + Real.log (d i) = c + β * k i) :
    (∑ i, v i * (-Real.log (τ i))) + (∑ i, v i * Real.log (d i)) =
      c * (∑ i, v i) + β * (∑ i, v i * k i) := by
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [← mul_add, h i]
  ring

/-- Exact finite change, including the relative entropy remainder. The
identity holds algebraically even for signed p with unit total mass. -/
theorem completion_balance (p τ d k : ι → ℝ) (c β : ℝ)
    (hp : ∑ i, p i = 1) (hτ : ∑ i, τ i = 1)
    (ht : ∀ i, 0 < τ i) (_hd : ∀ i, 0 < d i)
    (h : ∀ i, -Real.log (τ i) + Real.log (d i) = c + β * k i) :
    shannon p + (∑ i, p i * Real.log (d i)) -
      (shannon τ + ∑ i, τ i * Real.log (d i)) =
    β * ((∑ i, p i * k i) - ∑ i, τ i * k i) - kl p τ := by
  classical
  have P := weighted_score p τ d k c β h
  have T := weighted_score τ τ d k c β h
  rw [hp] at P
  rw [hτ] at T
  rw [mul_sub]
  linarith only [P, T, cap_firstLaw_exact p τ ht]

/-- In the pair experiment a uniform joint record gives τ i = d i / Z. -/
theorem pair_balance (p τ d : ι → ℝ) (Z : ℝ)
    (hp : ∑ i, p i = 1) (hτ : ∑ i, τ i = 1)
    (hd : ∀ i, 0 < d i) (hZ : 0 < Z) (h : ∀ i, τ i = d i / Z) :
    shannon p + (∑ i, p i * Real.log (d i)) -
      (shannon τ + ∑ i, τ i * Real.log (d i)) = -kl p τ := by
  have ht : ∀ i, 0 < τ i := fun i => by rw [h i]; exact div_pos (hd i) hZ
  have score := score_of_completion_weight τ d (fun _ => 0) Z 0 hZ hd
    (fun i => by simpa using h i)
  simpa using completion_balance p τ d (fun _ => 0) (Real.log Z) 0 hp hτ ht hd score

/-- The reference saturates a ceiling at fixed mean of the retained statistic. -/
theorem fixed_mean_ceiling (p τ d k : ι → ℝ) (c β : ℝ)
    (hp : ∑ i, p i = 1) (hτ : ∑ i, τ i = 1)
    (hn : ∀ i, 0 ≤ p i) (ht : ∀ i, 0 < τ i) (hd : ∀ i, 0 < d i)
    (h : ∀ i, -Real.log (τ i) + Real.log (d i) = c + β * k i)
    (hk : ∑ i, p i * k i = ∑ i, τ i * k i) :
    shannon p + (∑ i, p i * Real.log (d i)) ≤
      shannon τ + ∑ i, τ i * Real.log (d i) := by
  classical
  have e := completion_balance p τ d k c β hp hτ ht hd h
  rw [hk, sub_self, mul_zero, zero_sub] at e
  have nonneg := kl_nonneg p τ hn (fun i => (ht i).le)
    (fun i he => ((ht i).ne' he).elim) (hp.trans hτ.symm)
  exact sub_nonpos.mp (e.le.trans (neg_nonpos.mpr nonneg))

/-- The two first-order pairings cancel on normalized, fixed-mean tangents. -/
theorem fixed_mean_tangent (v τ d k : ι → ℝ) (c β : ℝ)
    (h : ∀ i, -Real.log (τ i) + Real.log (d i) = c + β * k i)
    (hv : ∑ i, v i = 0) (hk : ∑ i, v i * k i = 0) :
    (∑ i, v i * (-Real.log (τ i))) + (∑ i, v i * Real.log (d i)) = 0 := by
  rw [weighted_score v τ d k c β h, hv, hk, mul_zero, mul_zero, zero_add]

#print axioms score_of_completion_weight
#print axioms completion_balance
#print axioms pair_balance
#print axioms fixed_mean_ceiling
#print axioms fixed_mean_tangent

end Janus
