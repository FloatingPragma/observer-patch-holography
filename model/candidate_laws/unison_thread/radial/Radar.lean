import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Conditional radar comparisons for finite observer records. In a flat
inertial chart P = t − r and F = t + r in units of the reference clock.
The interpretation of the recorded access bounds and the association
of proper durations to consecutive events are hypotheses.
-/

namespace Thread.Radar

open Finset

/-- A flat segment has A = 1 if the radial change is no larger than the
spatial displacement. Neither straight motion nor a direction map is needed. -/
theorem flat {dt dr distance τ : ℝ} (future : 0 ≤ dt)
    (radial : dr ^ 2 ≤ distance ^ 2) (clock : τ ^ 2 ≤ dt ^ 2 - distance ^ 2) :
    0 ≤ dt - dr ∧ 0 ≤ dt + dr ∧ τ ^ 2 ≤ (dt - dr) * (dt + dr) := by
  have h : dr ^ 2 ≤ dt ^ 2 := by linarith [sq_nonneg τ]
  have bound := (sq_le_sq.mp h)
  rw [abs_of_nonneg future, abs_le] at bound
  exact ⟨sub_nonneg.mpr bound.2, by linarith [bound.1], by linarith⟩

/-- Only the outer sides of the two radar bins are required. Obtaining
the bins from records may require knowing that a missing path is spacelike. -/
theorem bins {p₀ p₁ f₀ f₁ P₀ P₁ F₀ F₁ : ℝ}
    (past₀ : p₀ ≤ P₀) (past₁ : P₁ ≤ p₁ + 1)
    (future₀ : f₀ - 1 ≤ F₀) (future₁ : F₁ ≤ f₁) :
    P₁ - P₀ ≤ 1 + (p₁ - p₀) ∧ F₁ - F₀ ≤ 1 + (f₁ - f₀) := by
  constructor <;> linarith

variable {ι : Type*} {s : Finset ι} {dP dF dτ : ι → ℝ} {A : ℝ}

/-- Cauchy across the actual segments, allowing vanishing null increments.
The sums in past and future include the endpoint bin uncertainty once. -/
theorem span {Δp Δf : ℝ} (scale : 0 ≤ A)
    (hp : ∀ i ∈ s, 0 ≤ dP i) (hf : ∀ i ∈ s, 0 ≤ dF i)
    (ht : ∀ i ∈ s, 0 ≤ dτ i)
    (segment : ∀ i ∈ s, dτ i ^ 2 ≤ A * dP i * dF i)
    (past : ∑ i ∈ s, dP i ≤ 1 + Δp)
    (future : ∑ i ∈ s, dF i ≤ 1 + Δf) :
    (∑ i ∈ s, dτ i) ^ 2 ≤ A * (1 + Δp) * (1 + Δf) := by
  have h (i : ι) (hi : i ∈ s) : 0 ≤ A * dP i := mul_nonneg scale (hp i hi)
  let r (i : ι) := Real.sqrt (A * dP i * dF i)
  have bound : ∑ i ∈ s, dτ i ≤ ∑ i ∈ s, r i :=
    sum_le_sum fun i hi => Real.le_sqrt_of_sq_le (segment i hi)
  have cs := sum_sq_le_sum_mul_sum_of_sq_eq_mul (r := r) s h hf
    (fun i hi => Real.sq_sqrt (mul_nonneg (h i hi) (hf i hi)))
  rw [← mul_sum] at cs
  refine ((pow_le_pow_left₀ (sum_nonneg ht) bound 2).trans cs).trans ?_
  exact mul_le_mul (mul_le_mul_of_nonneg_left past scale) future
    (sum_nonneg hf) (mul_nonneg scale ((sum_nonneg hp).trans past))

/-- If both recorded bins repeat over two units of claimed proper time,
the segment coefficient must be at least four. -/
theorem twoTicks (scale : 0 ≤ A)
    (hp : ∀ i ∈ s, 0 ≤ dP i) (hf : ∀ i ∈ s, 0 ≤ dF i)
    (ht : ∀ i ∈ s, 0 ≤ dτ i)
    (segment : ∀ i ∈ s, dτ i ^ 2 ≤ A * dP i * dF i)
    (past : ∑ i ∈ s, dP i ≤ 1) (future : ∑ i ∈ s, dF i ≤ 1)
    (ticks : ∑ i ∈ s, dτ i = 2) :
    4 ≤ A := by
  have bound := span (Δp := 0) (Δf := 0) scale hp hf ht segment
    (by simpa using past) (by simpa using future)
  rw [ticks] at bound
  linarith

/-- A common positive rate c and its reciprocal disappear. X and Z are
the two nonnegative squared durations. No separate signs on the factors
of the upper bounds are needed once both inequalities hold. -/
theorem reciprocal {X Y Z W B c : ℝ} (rate : 0 < c) (hx : 0 ≤ X) (hz : 0 ≤ Z)
    (first : c ^ 2 * X ≤ A * Y) (second : Z ≤ c ^ 2 * B * W) :
    X * Z ≤ A * B * Y * W := by
  apply le_of_mul_le_mul_left _ (sq_pos_of_pos rate)
  calc
    c ^ 2 * (X * Z) = (c ^ 2 * X) * Z := by ring
    _ ≤ A * Y * (c ^ 2 * B * W) :=
      mul_le_mul first second hz ((mul_nonneg (sq_nonneg c) hx).trans first)
    _ = _ := by ring

assert_no_sorry flat
assert_no_sorry bins
assert_no_sorry span
assert_no_sorry twoTicks
assert_no_sorry reciprocal
#print axioms flat
#print axioms bins
#print axioms span
#print axioms twoTicks
#print axioms reciprocal

end Thread.Radar
