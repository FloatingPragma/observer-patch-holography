import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.GCongr

/-! Finite decoding bounds for one pooled comparison. Inputs here are messages.
The calibrated probability inequalities are supplied by the detector audit. -/
namespace ReciprocalSeam.Terminal

open Finset

variable {X Y : Type*} [Fintype X] [Fintype Y]

/-- Summed success cannot exceed the mass of a common upper envelope.
The receiver may randomize, or fail to return any answer. -/
theorem envelope (p d : X → Y → ℝ) (q : Y → ℝ) (s : ℝ)
    (h : ∀ x y, p x y ≤ q y) (hq : ∀ y, 0 ≤ q y)
    (hd : ∀ x y, 0 ≤ d x y) (mass : ∀ y, ∑ x, d x y ≤ 1)
    (ok : ∀ x, s ≤ ∑ y, p x y * d x y) :
    (Fintype.card X : ℝ) * s ≤ ∑ y, q y := by
  calc
    _ = ∑ _ : X, s := by simp
    _ ≤ ∑ x, ∑ y, p x y * d x y := sum_le_sum fun x _ => ok x
    _ = ∑ y, ∑ x, p x y * d x y := sum_comm
    _ ≤ ∑ y, q y := by
      apply sum_le_sum
      intro y _
      calc
        _ ≤ ∑ x, q y * d x y :=
          sum_le_sum fun x _ => mul_le_mul_of_nonneg_right (h x y) (hd x y)
        _ = q y * ∑ x, d x y := (mul_sum ..).symm
        _ ≤ _ := mul_le_of_le_one_right (hq y) (mass y)

/-- The likelihood cutoff costs at most the 5/4 moment divided by the
fourth root of the cutoff. r is the fourth root of p/q. -/
theorem split {p q d r t : ℝ} (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hd : 0 ≤ d) (hr : 0 ≤ r)
    (ht : 0 < t) (root : p ≤ q * r^4) :
    (p - p*r/t) * d ≤ t^4 * q * d := by
  apply mul_le_mul_of_nonneg_right _ hd
  by_cases h : r ≤ t
  · have hr4 := pow_le_pow_left₀ hr h 4
    have hpr := div_nonneg (mul_nonneg hp hr) ht.le
    nlinarith [mul_le_mul_of_nonneg_left hr4 hq]
  · have hh : p ≤ p*r/t := (le_div_iff₀ ht).mpr
      (mul_le_mul_of_nonneg_left (le_of_not_ge h) hp)
    exact (sub_nonpos.mpr hh).trans (mul_nonneg (by positivity) hq)

/-- With s total success per message and moment at most t*s/2, the retained
success after removing the tail is at least s/2 per message. -/
theorem moment (p d r : X → Y → ℝ) (q : Y → ℝ) {s t : ℝ}
    (hp : ∀ x y, 0 ≤ p x y) (hq : ∀ y, 0 ≤ q y)
    (hd : ∀ x y, 0 ≤ d x y) (hd1 : ∀ x y, d x y ≤ 1)
    (mass : ∀ y, ∑ x, d x y ≤ 1) (hr : ∀ x y, 0 ≤ r x y)
    (ht : 0 < t) (root : ∀ x y, p x y ≤ q y * (r x y)^4)
    (bound : ∀ x, ∑ y, p x y * r x y ≤ t * (s/2))
    (ok : ∀ x, s ≤ ∑ y, p x y * d x y)
    (total : ∑ y, q y ≤ 1) :
    (Fintype.card X : ℝ) * (s/2) ≤ t^4 := by
  let f := fun x y => (p x y - p x y * r x y / t) * d x y
  have lower (x : X) : s/2 ≤ ∑ y, f x y := by
    have h : ∑ y, p x y * r x y / t * d x y ≤ s/2 := by
      calc
        _ ≤ ∑ y, p x y * r x y / t := sum_le_sum fun y _ =>
          mul_le_of_le_one_right (div_nonneg (mul_nonneg (hp x y) (hr x y)) ht.le) (hd1 x y)
        _ = (∑ y, p x y * r x y) / t := by simp only [div_eq_mul_inv, sum_mul]
        _ ≤ s/2 := (div_le_iff₀ ht).mpr (by linarith [bound x])
    simp only [f, sub_mul, sum_sub_distrib]
    linarith [ok x]
  calc
    _ = ∑ _ : X, s/2 := by simp
    _ ≤ ∑ x, ∑ y, f x y := sum_le_sum fun x _ => lower x
    _ = ∑ y, ∑ x, f x y := sum_comm
    _ ≤ ∑ y, t^4 * q y := by
      apply sum_le_sum
      intro y _
      calc
        _ ≤ ∑ x, t^4 * q y * d x y := sum_le_sum fun x _ =>
          split (hp x y) (hq y) (hd x y) (hr x y) ht (root x y)
        _ = t^4 * q y * ∑ x, d x y := (mul_sum ..).symm
        _ ≤ _ := mul_le_of_le_one_right (mul_nonneg (by positivity) (hq y)) (mass y)
    _ = t^4 * ∑ y, q y := (mul_sum ..).symm
    _ ≤ _ := mul_le_of_le_one_right (by positivity) total

/-- One more fresh read, possibly chosen using the previous outputs. -/
theorem extend (a : X → ℝ) (b : X → Y → ℝ) {u v : ℝ}
    (ha : ∀ x, 0 ≤ a x) (hv : 0 ≤ v)
    (prior : ∑ x, a x ≤ u) (next : ∀ x, ∑ y, b x y ≤ v) :
    ∑ x, ∑ y, a x * b x y ≤ u * v := by
  simp_rw [← mul_sum]
  exact (sum_le_sum fun x _ => mul_le_mul_of_nonneg_left (next x) (ha x)).trans
    (by rw [← sum_mul]; exact mul_le_mul_of_nonneg_right prior hv)

end ReciprocalSeam.Terminal
