import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Comparisons of signed sources on six directions of a common proper frame. -/
namespace ReciprocalSeam.Exterior
set_option autoImplicit false

/-- A tangent and chord give the optimal direction bounds for a convex
opposite-pair response on squared cosines. -/
theorem frame (F : ℝ → ℝ) (x y z k : ℝ) (angle : x+y+z=1)
    (support : ∀ t ∈ ({x,y,z} : Set ℝ), F (1/3) + k*(t-1/3) ≤ F t)
    (chord : ∀ t ∈ ({x,y,z} : Set ℝ), F t ≤ (1-t)*F 0 + t*F 1) :
    3*F (1/3) ≤ F x+F y+F z ∧ F x+F y+F z ≤ 2*F 0+F 1 := by
  constructor
  · linarith only [support x (by simp),support y (by simp),support z (by simp),
      congrArg (fun u : ℝ => k*u) angle]
  · linarith only [chord x (by simp),chord y (by simp),chord z (by simp),
      congrArg (fun u : ℝ => u*F 0) angle, congrArg (fun u : ℝ => u*F 1) angle]

/-- Separate positive and negative populations. -/
theorem signed {ι : Type*} [Fintype ι] (p n k : ι → ℝ) (a b : ℝ)
    (hp : ∀ i, 0 ≤ p i) (hn : ∀ i, 0 ≤ n i) (bounds : ∀ i, a ≤ k i ∧ k i ≤ b) :
    (∑ i, p i)*a - (∑ i, n i)*b ≤ ∑ i, (p i - n i)*k i ∧
    ∑ i, (p i - n i)*k i ≤ (∑ i, p i)*b - (∑ i, n i)*a := by
  simp only [Finset.sum_mul, ← Finset.sum_sub_distrib]
  constructor
  · apply Finset.sum_le_sum
    intro i _
    rw [sub_mul]
    exact sub_le_sub (mul_le_mul_of_nonneg_left (bounds i).1 (hp i))
                     (mul_le_mul_of_nonneg_left (bounds i).2 (hn i))
  · apply Finset.sum_le_sum
    intro i _
    rw [sub_mul]
    exact sub_le_sub (mul_le_mul_of_nonneg_left (bounds i).2 (hp i))
                     (mul_le_mul_of_nonneg_left (bounds i).1 (hn i))

/-- Pair-averaged null Ricci integrals and timelike Ricci flux on the same volume. -/
theorem common_region (timelike n₁ n₂ n₃ energy s₁ s₂ s₃ κ : ℝ)
    (a : 2*timelike = κ*(energy+s₁+s₂+s₃))
    (x : n₁=κ*(energy+s₁)) (y : n₂=κ*(energy+s₂)) (z : n₃=κ*(energy+s₃)) :
    (n₁+n₂+n₃)/2 - timelike = κ*energy := by linarith

assert_no_sorry frame
assert_no_sorry signed
assert_no_sorry common_region
end ReciprocalSeam.Exterior
