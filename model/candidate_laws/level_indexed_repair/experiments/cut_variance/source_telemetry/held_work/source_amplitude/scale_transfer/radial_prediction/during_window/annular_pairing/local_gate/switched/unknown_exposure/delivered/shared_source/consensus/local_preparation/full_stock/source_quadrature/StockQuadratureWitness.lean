import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.StockQuadratureWitness

/-- Count-once fullness fixes the central marginal and the two indicated joint
events. The covariance of X₁ and X₃ uses X₃ minus P(X₁=0,X₃=1). -/
theorem pair_margins (p₁ p₂ p₃ c₁₂ c₁₃ : ℝ)
    (central : p₁ = 3/8)
    (cov₁₂ : c₁₂ = 1/4 - p₁*p₂)
    (cov₁₃ : c₁₃ = p₃ - 3/8 - p₁*p₃)
    (zero₁₂ : c₁₂ = 0) (zero₁₃ : c₁₃ = 0) :
    p₂ = 2/3 ∧ p₃ = 3/5 := by
  subst p₁
  constructor <;> linarith

/-- Under these zero covariances and Cov(X₂,X₃)=0, the variance of the
two-source boundary payment count is fixed, even if X₀ is never observed. -/
theorem held_cut (p₂ p₃ : ℝ) (h₂ : p₂ = 2/3) (h₃ : p₃ = 3/5) :
    p₂*(1-p₂) + p₃*(1-p₃) = 104/225 := by
  rw [h₂,h₃]
  norm_num

/-- At fixed marginal probabilities, each change in the measured variance
of a two-source sum is twice its corresponding change in covariance. -/
theorem two_cut_contrast (dv₁₂ dv₁₃ dc₁₂ dc₁₃ : ℝ)
    (first : dv₁₂ = 2*dc₁₂) (second : dv₁₃ = 2*dc₁₃) (l₂ l₃ : ℝ) :
    (l₃ - l₂)*dc₁₃ - l₂*dc₁₂ = ((l₃ - l₂)*dv₁₃-l₂*dv₁₂)/2 := by
  rw [first, second]
  ring

theorem bernoulli_equal (p : ℝ) (h : p*(1-p) = 15/64) :
    p = 3/8 ∨ p = 5/8 := by
  have zero : (p-3/8)*(p-5/8)=0 := by nlinarith
  rcases mul_eq_zero.mp zero with h₁ | h₂
  · left; linarith
  · right; linarith

/-- With equal observed variances the two special pairs both fail
quadrature by a nonzero amount. These bounds are attained simultaneously. -/
theorem covariance_floor (p₂ p₃ : ℝ)
    (h₂ : p₂*(1-p₂) = 15/64) (h₃ : p₃*(1-p₃) = 15/64) :
    (1:ℝ)/64 ≤ |1/4 - (3/8)*p₂| ∧
    (1:ℝ)/64 ≤ |p₃ - 3/8 - (3/8)*p₃| := by
  obtain h | h := bernoulli_equal p₂ h₂ <;> rw [h]
  all_goals obtain h' | h' := bernoulli_equal p₃ h₃ <;> rw [h'] <;> norm_num

end OPH.StockQuadratureWitness
