import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.GCongr

/-! Pairing a fresh second read with a first and bounding finite decoding.
The table probabilities and conditional independence are hypotheses. -/
namespace ReciprocalSeam.Paired

open Finset

variable {X Y Z A : Type*} [Fintype X] [Fintype Y] [Fintype Z]

/-- A reader may change the next analyzer after seeing the first click. -/
theorem adaptive (first pending : Y → ℝ) (second : Y → A → Z → ℝ)
    (choose : Y → A) {u : ℝ} (nonneg : ∀ y, 0 ≤ first y)
    (reserve : ∀ y a, ∑ z, second y a z ≤ pending y)
    (pair : ∑ y, first y * pending y ≤ u) :
    ∑ y, ∑ z, first y * second y (choose y) z ≤ u := by
  simp_rw [← mul_sum]
  exact (sum_le_sum fun y _ =>
    mul_le_mul_of_nonneg_left (reserve y (choose y)) (nonneg y)).trans pair

/-- One step on a finite record tree. V and W are the products of all
remaining moment bounds before and after this step respectively. -/
theorem interleave (prior V : X → ℝ) (next W : X → Y → ℝ)
    (h : ∀ x, 0 ≤ prior x)
    (step : ∀ x, ∑ y, next x y * W x y ≤ V x) :
    ∑ x, ∑ y, prior x * (next x y * W x y) ≤ ∑ x, prior x * V x := by
  simp_rw [← mul_sum]
  exact sum_le_sum fun x _ => mul_le_mul_of_nonneg_left (step x) (h x)

/-- Split the likelihood ratio at t^n for a common reference q. -/
theorem unit_cost {p d r t q : ℝ} {n : ℕ} (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hd : 0 ≤ d) (hd1 : d ≤ 1) (hr : 0 ≤ r) (ht : 0 < t)
    (covers : p ≤ q * r^n) :
    p*d ≤ p*r/t + t^n*q*d := by
  by_cases h : r ≤ t
  · have hle : p ≤ t^n*q := by
      rw [mul_comm]
      exact covers.trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hr h n) hq)
    exact le_add_of_nonneg_of_le (by positivity) (mul_le_mul_of_nonneg_right hle hd)
  · have hle : p ≤ p*r/t :=
      (le_div_iff₀ ht).mpr (mul_le_mul_of_nonneg_left (le_of_not_ge h) hp)
    exact le_add_of_le_of_nonneg ((mul_le_of_le_one_right hp hd1).trans hle)
      (by positivity)

/-- Finite likelihood bound for arbitrary natural n, here n = 64.
Put t = 2 times the upper moment divided by the minimum success s. -/
theorem decoding (p d r : X → Y → ℝ) (q : Y → ℝ) {s t : ℝ} {n : ℕ}
    (hp : ∀ x y, 0 ≤ p x y) (hq : ∀ y, 0 ≤ q y)
    (hd : ∀ x y, 0 ≤ d x y) (hd1 : ∀ x y, d x y ≤ 1)
    (mass : ∀ y, ∑ x, d x y ≤ 1) (hr : ∀ x y, 0 ≤ r x y)
    (ht : 0 < t) (root : ∀ x y, p x y ≤ q y * (r x y)^n)
    (bound : ∀ x, ∑ y, p x y * r x y ≤ t * (s/2))
    (ok : ∀ x, s ≤ ∑ y, p x y * d x y) (total : ∑ y, q y ≤ 1) :
    (Fintype.card X : ℝ) * (s/2) ≤ t^n := by
  have retained (x : X) : s/2 ≤ ∑ y, t^n * q y * d x y := by
    have tail : ∑ y, p x y * r x y / t ≤ s/2 := by
      calc
        _ = (∑ y, p x y * r x y) / t := by simp only [div_eq_mul_inv, sum_mul]
        _ ≤ s/2 := (div_le_iff₀ ht).mpr (by linarith [bound x])
    have cost := (ok x).trans (sum_le_sum fun y _ =>
      unit_cost (hp x y) (hq y) (hd x y) (hd1 x y) (hr x y) ht (root x y))
    rw [sum_add_distrib] at cost
    linarith
  calc
    _ = ∑ _ : X, s/2 := by simp
    _ ≤ ∑ x, ∑ y, t^n * q y * d x y := sum_le_sum fun x _ => retained x
    _ = ∑ y, ∑ x, t^n * q y * d x y := sum_comm
    _ ≤ ∑ y, t^n * q y := by
      apply sum_le_sum
      intro y _
      rw [← mul_sum]
      exact mul_le_of_le_one_right (mul_nonneg (by positivity) (hq y)) (mass y)
    _ = t^n * ∑ y, q y := (mul_sum ..).symm
    _ ≤ _ := mul_le_of_le_one_right (by positivity) total

end ReciprocalSeam.Paired
