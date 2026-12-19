import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two signed contrasts on one set of detector openings. Each opening
appears once with the same residual μ in both comparisons. Either vector
can be zero outside its own support. The two lower limits must hold
jointly. Orthogonality is a finite check on the actual weights.

The optical conclusion uses the same conditional calibration as
`Shuttle.Focus.fixed` in ../propagation/Focus.lean. -/

namespace Shuttle.Beacon.Pair

open Finset

variable {ι : Type*} {s : Finset ι} {w₁ w₂ μ : ι → ℝ} {L₁ L₂ B₁ B₂ : ℝ}

/-- Combine two orthogonal contrasts while counting shared samples once. -/
theorem pythagorean
    (pos₁ : 0 < L₁) (pos₂ : 0 < L₂) (size₁ : 0 < B₁) (size₂ : 0 < B₂)
    (first : L₁ ≤ ∑ i ∈ s, w₁ i * μ i)
    (second : L₂ ≤ ∑ i ∈ s, w₂ i * μ i)
    (norm₁ : ∑ i ∈ s, w₁ i ^ 2 = B₁) (norm₂ : ∑ i ∈ s, w₂ i ^ 2 = B₂)
    (orthogonal : ∑ i ∈ s, w₁ i * w₂ i = 0) :
    L₁ ^ 2 / B₁ + L₂ ^ 2 / B₂ ≤ ∑ i ∈ s, μ i ^ 2 := by
  let x := L₁ / B₁
  let y := L₂ / B₂
  let w (i : ι) := x * w₁ i + y * w₂ i
  let A := L₁ ^ 2 / B₁ + L₂ ^ 2 / B₂
  have pos : 0 < A := by unfold A; positivity
  have reading : A ≤ ∑ i ∈ s, w i * μ i := by
    calc
      A = x * L₁ + y * L₂ := by unfold A x y; ring
      _ ≤ x * (∑ i ∈ s, w₁ i * μ i) + y * (∑ i ∈ s, w₂ i * μ i) :=
        add_le_add (mul_le_mul_of_nonneg_left first (div_nonneg pos₁.le size₁.le))
          (mul_le_mul_of_nonneg_left second (div_nonneg pos₂.le size₂.le))
      _ = _ := by
        rw [mul_sum, mul_sum, ← sum_add_distrib]
        exact sum_congr rfl fun i _ => by unfold w; ring
  have size : ∑ i ∈ s, w i ^ 2 = A := by
    calc
      _ = ∑ i ∈ s, (x ^ 2 * w₁ i ^ 2 + y ^ 2 * w₂ i ^ 2 +
            2 * x * y * (w₁ i * w₂ i)) :=
        sum_congr rfl fun i _ => by unfold w; ring
      _ = A := by
        rw [sum_add_distrib, sum_add_distrib, ← mul_sum, ← mul_sum, ← mul_sum,
          norm₁, norm₂, orthogonal, mul_zero, add_zero]
        unfold A x y
        field_simp
  have bound := (pow_le_pow_left₀ pos.le reading 2).trans
    (sum_mul_sq_le_sq_mul_sq s w μ)
  rw [size, sq A] at bound
  exact (mul_le_mul_iff_right₀ pos).mp bound

/-- For the very same μ, a positive common flux conversion and the two
aperture inequalities yield a lower limit on area-weighted focusing. -/
theorem focusing {a E F : ι → ℝ} {κ e : ℝ}
    (pos₁ : 0 < L₁) (pos₂ : 0 < L₂) (size₁ : 0 < B₁) (size₂ : 0 < B₂)
    (first : L₁ ≤ ∑ i ∈ s, w₁ i * μ i)
    (second : L₂ ≤ ∑ i ∈ s, w₂ i * μ i)
    (norm₁ : ∑ i ∈ s, w₁ i ^ 2 = B₁) (norm₂ : ∑ i ∈ s, w₂ i ^ 2 = B₂)
    (orthogonal : ∑ i ∈ s, w₁ i * w₂ i = 0)
    (coupling : 0 < κ) (unit : 0 < e) (area : ∀ i ∈ s, 0 < a i)
    (electric : ∀ i ∈ s, (e * μ i) ^ 2 / (2 * a i) ≤ E i)
    (optical : ∀ i ∈ s, (4 * κ / 3) * E i ≤ F i) :
    (2 * κ * e ^ 2 / 3) * (L₁ ^ 2 / B₁ + L₂ ^ 2 / B₂) ≤ ∑ i ∈ s, a i * F i := by
  have signal := pythagorean pos₁ pos₂ size₁ size₂ first second norm₁ norm₂ orthogonal
  have point (i : ι) (hi : i ∈ s) : (2 * κ * e ^ 2 / 3) * μ i ^ 2 ≤ a i * F i := by
    have ha := area i hi
    have h := (div_le_iff₀' (mul_pos (by norm_num : (0 : ℝ) < 2) ha)).mp (electric i hi)
    calc
      _ = (2 * κ / 3) * (e * μ i) ^ 2 := by ring
      _ ≤ (2 * κ / 3) * (2 * a i * E i) := mul_le_mul_of_nonneg_left h (by positivity)
      _ = a i * ((4 * κ / 3) * E i) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left (optical i hi) ha.le
  exact (mul_le_mul_of_nonneg_left signal (by positivity : 0 ≤ 2 * κ * e ^ 2 / 3)).trans
    ((mul_sum _ _ _).le.trans (sum_le_sum point))

assert_no_sorry pythagorean
assert_no_sorry focusing
#print axioms pythagorean
#print axioms focusing

end Shuttle.Beacon.Pair
