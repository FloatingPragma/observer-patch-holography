import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A probability bound for every matching of independently measured
terminal frequencies. A common history law is quantified over, never
postulated to be a further physical observation. -/
namespace ReciprocalSeamV4.DriftPlanes
open Finset

variable {α : Type*}

noncomputable def mean (s : Finset α) (p f : α → ℝ) : ℝ :=
  ∑ x ∈ s, p x * f x

/-- A path in its own plane through BC can pass at most two of the
four tests. A path missing BC pays both bonus points. -/
theorem bound (s : Finset α) (p bc hits outside : α → ℝ)
    (positive : ∀ x ∈ s, 0 ≤ p x) (mass : ∑ x ∈ s, p x = 1)
    (start : ∀ x ∈ s, bc x = 0 ∨ bc x = 1)
    (flag : ∀ x ∈ s, outside x = 0 ∨ outside x = 1)
    (upper : ∀ x ∈ s, hits x ≤ 4)
    (planar : ∀ x ∈ s, bc x = 1 → outside x = 0 → hits x ≤ 2) :
    mean s p hits + 2 * mean s p bc ≤ 4 + 2 * mean s p outside := by
  have h : ∑ x ∈ s, p x * (hits x + 2 * bc x) ≤
      ∑ x ∈ s, p x * (4 + 2 * outside x) := by
    refine sum_le_sum fun x hx => mul_le_mul_of_nonneg_left ?_ (positive x hx)
    have u := upper x hx
    rcases start x hx with a | a <;> rcases flag x hx with b | b
    · linarith
    · linarith
    · linarith [planar x hx a b]
    · linarith
  have split (f g : α → ℝ) :
      ∑ x ∈ s, p x * (f x + 2 * g x) = mean s p f + 2 * mean s p g := by
    unfold mean
    rw [Finset.mul_sum, ← sum_add_distrib]
    exact sum_congr rfl fun _ _ => by ring
  have four : mean s p (fun _ => 4) = 4 := by
    unfold mean
    rw [← Finset.sum_mul, mass,one_mul]
  rw [split hits bc, split (fun _ => 4) outside, four] at h
  exact h

/-- The four inferred frequency bounds already pay for a positive
fraction of records outside the individually chosen planes. -/
theorem certified (p s w : ℝ) (cover : s ≤ 4+2*p)
    (reading : 44455/10000 ≤ w) (allowance : w-s ≤ 85/100000) :
    2223/10000 < p := by linarith

/-- Completion of squares for the restriction to the two permitted
launch orders. Apply to the real and imaginary parts of both entries. -/
theorem positive (a b u v x y z w : ℝ)
    (diag : 0 < a) (minor : 0 ≤ a*b-u^2-v^2) :
    0 ≤ a*(x^2+y^2)+b*(z^2+w^2)+2*(x*(u*z-v*w)+y*(v*z+u*w)) := by
  apply nonneg_of_mul_nonneg_right _ diag
  have k := mul_nonneg minor (add_nonneg (sq_nonneg z) (sq_nonneg w))
  nlinarith only [k, sq_nonneg (a*x+u*z-v*w), sq_nonneg (a*y+v*z+u*w)]

assert_no_sorry bound
assert_no_sorry certified
assert_no_sorry positive
end ReciprocalSeamV4.DriftPlanes
