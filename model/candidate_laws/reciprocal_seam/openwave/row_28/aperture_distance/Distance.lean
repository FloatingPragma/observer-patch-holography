import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar tests for angular distances. T denotes t², B denotes |b|,
c denotes the cosine of the opening. The ray identities are hypotheses. -/
namespace ApertureDistance

/-- Divide the timelike norm identity by T²/4. -/
theorem norm_identity {A B T k : ℝ} (pos : 0 < T)
    (norm : (A * T / 2)^2 - B^2 * T^2 / 4 = T + k * T^2 / 4) :
    A^2 - B^2 = k + 4 / T := by
  rw [← sub_eq_iff_eq_add', eq_div_iff pos.ne']
  apply mul_right_cancel₀ pos.ne'
  nlinarith only [norm]

/-- Retain the curvature term so equality can constrain k. The upper
cosine bound follows already from positive distances and T. -/
theorem opening {A B T k D₁ D₂ c : ℝ} (pos : 0 < T)
    (one : 0 < D₁) (two : 0 < D₂) (angle : -1 ≤ c)
    (ray : T = 2 * D₁ * D₂ * (1 - c))
    (norm : A^2 - B^2 = k + 4 / T) :
    k + 1 / (D₁ * D₂) ≤ A^2 - B^2 := by
  rw [norm]
  apply add_le_add_right
  rw [div_le_div_iff₀ (mul_pos one two) pos]
  nlinarith only [ray, mul_nonneg (mul_pos one two).le (sub_nonneg.mpr angle)]

theorem bound {A B T k D₁ D₂ c : ℝ} (pos : 0 < T) (curv : 0 ≤ k)
    (one : 0 < D₁) (two : 0 < D₂) (angle : -1 ≤ c)
    (ray : T = 2 * D₁ * D₂ * (1 - c))
    (norm : (A * T / 2)^2 - B^2 * T^2 / 4 = T + k * T^2 / 4) :
    1 / (D₁ * D₂) ≤ A^2 - B^2 := by
  have h := opening pos one two angle ray (norm_identity pos norm)
  linarith only [h, curv]

/-- A reciprocal sightline has D₁ = D₂ = 1/y. -/
theorem reciprocal {A B T k y c : ℝ} (pos : 0 < T) (bright : 0 < y)
    (angle : -1 ≤ c) (ray : T = 2 * (1/y) * (1/y) * (1 - c))
    (norm : A^2 - B^2 = k + 4 / T) :
    k + y^2 ≤ A^2 - B^2 := by
  have h := opening pos (one_div_pos.mpr bright) (one_div_pos.mpr bright) angle ray norm
  simpa only [one_div, ← mul_inv, inv_inv, sq] using h

/-- One reading at least A suffices. -/
theorem rigidity {A B k y : ℝ} (a : 0 ≤ A) (curv : 0 ≤ k)
    (high : A ≤ y) (estimate : k + y^2 ≤ A^2 - B^2) :
    B = 0 ∧ k = 0 := by
  have sqs := mul_le_mul high high a (a.trans high)
  have zero : B^2 = 0 := by nlinarith only [sqs, estimate, curv, sq_nonneg B]
  exact ⟨sq_eq_zero_iff.mp zero, by nlinarith only [sqs, estimate, curv, zero]⟩

/-- Project a positively balanced family of sky directions on b.
The projected balance is the displayed zero sum since yᵢ − A = b · nᵢ. -/
theorem balanced {ι : Type*} {s : Finset ι} {y w : ι → ℝ} {A : ℝ}
    (seen : s.Nonempty) (pos : ∀ i ∈ s, 0 < w i)
    (balance : ∑ i ∈ s, w i * (y i - A) = 0) :
    ∃ i ∈ s, A ≤ y i := by
  by_contra! low
  have h : ∑ i ∈ s, w i * (y i - A) < ∑ _i ∈ s, (0 : ℝ) :=
    Finset.sum_lt_sum_of_nonempty seen fun i hi =>
      mul_neg_of_pos_of_neg (pos i hi) (sub_neg.mpr (low i hi))
  simp [balance] at h

theorem balanced_rigidity {ι : Type*} {s : Finset ι} {y w : ι → ℝ} {A B k : ℝ}
    (seen : s.Nonempty) (pos : ∀ i ∈ s, 0 < w i)
    (balance : ∑ i ∈ s, w i * (y i - A) = 0) (a : 0 ≤ A) (curv : 0 ≤ k)
    (estimate : ∀ i ∈ s, k + (y i)^2 ≤ A^2 - B^2) :
    B = 0 ∧ k = 0 := by
  obtain ⟨i, hi, high⟩ := balanced seen pos balance
  exact rigidity a curv high (estimate i hi)

/-- Compare two rotated clock products at the same invariant separation. -/
theorem rotated {P Q B C T k c : ℝ} (pos : 0 < T) (curv : 0 ≤ k)
    (clocks : 4 * P * Q = T / (1 + k * T / 4))
    (ray : 2 * B * C * (1 - c) = T) :
    B * C * (1 - c) / (2 * P * Q) = 1 + k * T / 4 := by
  have den : 0 < 1 + k * T / 4 := by linarith [mul_nonneg curv pos.le]
  have pq : 0 < 2 * P * Q := by linarith [div_pos pos den]
  rw [div_eq_iff pq.ne']
  have h := (eq_div_iff den.ne').mp clocks
  nlinarith only [ray, h]

assert_no_sorry norm_identity
assert_no_sorry opening
assert_no_sorry bound
assert_no_sorry reciprocal
assert_no_sorry rigidity
assert_no_sorry balanced
assert_no_sorry balanced_rigidity
assert_no_sorry rotated
end ApertureDistance
