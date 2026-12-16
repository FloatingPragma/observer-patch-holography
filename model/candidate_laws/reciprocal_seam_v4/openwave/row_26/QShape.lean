import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One contact and a circulation orthogonal to the contact.
The field-price transfer and modal hypotheses are explicit. -/
namespace ReciprocalSeam.QShape
noncomputable section

variable {ι : Type*} [Fintype ι]

def cost (w x f : ι → ℝ) :=
  (∑ i, w i) * (∑ i, w i * x i * f i) - (∑ i, w i * x i) * (∑ i, w i * f i)

def pair (w x f : ι → ℝ) (i j : ι) :=
  w i * w j * ((x i-x j) * (f i-f j))

theorem pairs (w x f : ι → ℝ) :
    (∑ i, ∑ j, pair w x f i j) = 2 * cost w x f := by
  have expand (i j : ι) :
      pair w x f i j =
        w i * x i * f i * w j + w i * (w j * x j * f j)
        - w i * x i * (w j * f j) - w i * f i * (w j * x j) := by
    unfold pair
    ring
  unfold cost
  simp only [expand, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum,
    ← Finset.sum_mul]
  ring

/-- Positive weights on the visible support. For the decreasing case apply
this result to the negative of the price. -/
theorem constant (w x f : ι → ℝ) (h : ∀ i, 0 < w i)
    (mono : ∀ i j, 0 ≤ (x i-x j)*(f i-f j))
    (same : ∀ i j, x i = x j → f i = f j)
    (obs : cost w x f = 0) (i j : ι) : f i = f j := by
  have pos (k l : ι) : 0 ≤ pair w x f k l :=
    mul_nonneg (mul_pos (h k) (h l)).le (mono k l)
  have all : (∑ k, ∑ l, pair w x f k l) = 0 := by rw [pairs, obs, mul_zero]
  have row := (Finset.sum_eq_zero_iff_of_nonneg
    (fun k _ => Finset.sum_nonneg (fun l _ => pos k l))).mp all i (Finset.mem_univ i)
  have item := (Finset.sum_eq_zero_iff_of_nonneg
    (fun l _ => pos i l)).mp row j (Finset.mem_univ j)
  unfold pair at item
  have residual := (mul_eq_zero.mp item).resolve_left (mul_pos (h i) (h j)).ne'
  rcases mul_eq_zero.mp residual with h₁ | h₂
  · exact same i j (sub_eq_zero.mp h₁)
  · exact sub_eq_zero.mp h₂

theorem lower (w x f : ι → ℝ) (h : ∀ i, 0 ≤ w i) (b : ℝ)
    (slope : ∀ i j, b*((x i-x j)*(x i-x j)) ≤ (x i-x j)*(f i-f j)) :
    b * cost w x x ≤ cost w x f := by
  have le : b * (∑ i, ∑ j, pair w x x i j) ≤ ∑ i, ∑ j, pair w x f i j := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro j _
    unfold pair
    rw [mul_left_comm b]
    exact mul_le_mul_of_nonneg_left (slope i j) (mul_nonneg (h i) (h j))
  rw [pairs, pairs] at le
  linarith

/-- The weights here already include one power of the eigenvalue. -/
theorem floor (w x f : ι → ℝ) (h : ∀ i, 0 ≤ w i)
    (m₁ : (∑ i, w i) = 1/6) (m₂ : (∑ i, w i*x i) = 19/162)
    (m₃ : (∑ i, w i*x i*x i) = 65/729)
    (slope : ∀ i j, (1/6)*((x i-x j)*(x i-x j)) ≤ (x i-x j)*(f i-f j)) :
    29/1458 ≤ 4 * 486 / 108 * ((∑ i, w i*x i*f i) - (19/27)*(∑ i, w i*f i)) := by
  have le := lower w x f h (1/6) slope
  unfold cost at le
  rw [m₁, m₂, m₃] at le
  linarith only [le]

assert_no_sorry pairs
assert_no_sorry constant
assert_no_sorry lower
assert_no_sorry floor
end
end ReciprocalSeam.QShape
