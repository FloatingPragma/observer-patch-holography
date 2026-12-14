import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! A two-radius certificate for finite positive energy measurements.
The spatial ball interpretation and the independent total are hypotheses. -/

namespace ReciprocalSeam.OuterMass
open Finset
variable {α : Type}

noncomputable def loss (y : ℝ) := 5 - (max (9-y) 0 - max (4-y) 0)

theorem loss_formula (y : ℝ) : loss y = min 5 (max (y-4) 0) := by
  unfold loss
  rcases le_or_gt y 4 with h | h
  · rw [max_eq_left (by linarith : 0 ≤ 9-y), max_eq_left (by linarith : 0 ≤ 4-y),
        max_eq_right (by linarith : y-4 ≤ 0), min_eq_right (by norm_num : (0:ℝ) ≤ 5)]
    linarith
  rw [max_eq_right (by linarith : 4-y ≤ 0), max_eq_left (by linarith : 0 ≤ y-4)]
  rcases le_or_gt y 9 with h' | h'
  · rw [max_eq_left (by linarith : 0 ≤ 9-y), min_eq_right (by linarith : y-4 ≤ 5)]
    linarith
  rw [max_eq_right (by linarith : 9-y ≤ 0), min_eq_left (by linarith : 5 ≤ y-4)]
  linarith

noncomputable def ball (s : Finset α) (y a : α → ℝ) (r : ℝ) :=
  ∑ i ∈ s, max (r - y i) 0 * a i / 2

theorem loss_sum (s : Finset α) (y a : α → ℝ) :
    ∑ i ∈ s, loss (y i) * a i =
    5 * ∑ i ∈ s, a i - 2 * (ball s y a 9 - ball s y a 4) := by
  unfold ball
  rw [mul_sum, ← sum_sub_distrib, mul_sum, ← sum_sub_distrib]
  apply sum_congr rfl
  intro i _
  unfold loss
  ring

/-- One upper bound, on the blind mean of the two complete source readings.
Neither shape is constrained to a particular family. -/
theorem exterior (s : Finset α) (y a b : α → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (cap : ((∑ i ∈ s, a i) + ∑ i ∈ s, b i)/2 ≤ 60)
    (arms : ball s y a 9 - ball s y a 4 = 130)
    (other : ball s y b 9 - ball s y b 4 = 170)
    (j : α) (hj : j ∈ s) (out : 4 < y j) :
    a j = 0 ∧ b j = 0 := by
  have hp (i : α) : 0 ≤ loss (y i) := by
    rw [loss_formula]
    exact le_min (by norm_num) (le_max_right _ _)
  have h := single_le_sum (f := fun i => loss (y i) * a i + loss (y i) * b i)
    (fun i hi => add_nonneg (mul_nonneg (hp i) (ha i hi)) (mul_nonneg (hp i) (hb i hi))) hj
  simp only [sum_add_distrib, loss_sum] at h
  have pos : 0 < loss (y j) := by
    rw [loss_formula]
    exact lt_min (by norm_num) (lt_max_of_lt_left (by linarith))
  have hn : a j + b j ≤ 0 := by
    by_contra! ht
    linarith [mul_pos pos ht]
  constructor <;> linarith [ha j hj, hb j hj]

assert_no_sorry loss_formula
assert_no_sorry loss_sum
assert_no_sorry exterior

end ReciprocalSeam.OuterMass
