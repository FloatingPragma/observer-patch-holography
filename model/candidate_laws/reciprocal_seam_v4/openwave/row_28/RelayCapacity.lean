import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Util.AssertNoSorry

/-! A finite decoder bound. Each message has likelihood L(x,y) relative
to one common output law q. The second moment bound on the m-group
channel is an input from the channel calculation. -/

namespace ReciprocalSeam.RelayCapacity

variable {X Y : Type*} [Fintype X] [Fintype Y]

/-- Weighted Cauchy by completing the square. The decoder may declare
failure. Its probability of returning x on report y is d(x,y). -/
theorem cauchy (q : Y → ℝ) (L d : X → Y → ℝ) (K s : ℝ) (m : ℕ)
    (positive : ∀ y, 0 ≤ q y) (total : ∑ y, q y = 1)
    (decision : ∀ x y, 0 ≤ d x y ∧ d x y ≤ 1)
    (budget : ∀ y, ∑ x, d x y ≤ 1)
    (moment : ∀ x, ∑ y, q y * (L x y)^2 ≤ K^m)
    (success : (Fintype.card X : ℝ)*s = ∑ x, ∑ y, q y * L x y * d x y) :
    ((Fintype.card X : ℝ)*s)^2 ≤ (Fintype.card X : ℝ)*K^m := by
  let t := (Fintype.card X : ℝ)*s
  have units : ∑ x, ∑ y, q y * d x y ≤ 1 := by
    rw [Finset.sum_comm]
    apply le_trans _ total.le
    apply Finset.sum_le_sum
    intro y _
    rw [← Finset.mul_sum]
    exact mul_le_of_le_one_right (positive y) (budget y)
  have bound : 2*t * (∑ x, ∑ y, q y * L x y * d x y) ≤
      ∑ x, ∑ y, (q y * (L x y)^2 + t^2 * (q y * d x y)) := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro x _
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro y _
    obtain ⟨lo,hi⟩ := decision x y
    have h := mul_nonneg (sq_nonneg t)
      (mul_nonneg lo (sub_nonneg.mpr hi))
    linarith only [mul_nonneg (positive y) (sq_nonneg (L x y - t*d x y)),
      mul_nonneg (positive y) h]
  have cost : ∑ x, ∑ y, q y * (L x y)^2 ≤ (Fintype.card X : ℝ)*K^m := by
    calc
      _ ≤ ∑ _x : X, K^m := Finset.sum_le_sum fun x _ => moment x
      _ = _ := by simp
  simp only [Finset.sum_add_distrib, ← Finset.mul_sum, ← success] at bound
  change t^2 ≤ _
  change 2*t*t ≤ _ at bound
  linarith only [bound, cost, mul_le_mul_of_nonneg_left units (sq_nonneg t)]

/-- The verified one-group comparison constant yields a strict bound
for every positive number of independent groups at 95% average success. -/
theorem rate {M s : ℝ} {m : ℕ} (groups : 0 < m) (messages : 0 < M)
    (quality : 19/20 ≤ s) (bound : (M*s)^2 ≤ M*(75071/7680)^m) :
    M < 11^m := by
  have cap : (75071/7680 : ℝ)^m < 11^m * (19/20)^2 := by
    match m with
    | 0 => exact (Nat.lt_irrefl _ groups).elim
    | n+1 =>
      have h := pow_le_pow_left₀ (show (0:ℝ) ≤ 75071/7680 by norm_num)
        (show (75071/7680:ℝ) ≤ 11 by norm_num) n
      rw [pow_succ, pow_succ]
      linarith only [h, pow_pos (show (0:ℝ) < 11 by norm_num) n]
  have base : M*s^2 ≤ (75071/7680)^m := by
    apply le_of_mul_le_mul_left _ messages
    linarith only [bound]
  have q := pow_le_pow_left₀ (show (0:ℝ) ≤ 19/20 by norm_num) quality 2
  exact lt_of_mul_lt_mul_right
    (((mul_le_mul_of_nonneg_left q messages.le).trans base).trans_lt cap)
    (by norm_num)

assert_no_sorry cauchy
assert_no_sorry rate

end ReciprocalSeam.RelayCapacity
