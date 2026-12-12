import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

/-!
Weak static spherical branch, c = ℏ = 1. Use squared radii x and
mass lengths G M. The proper aperture, stationarity with the flat
diamond kernel and the transfer to motion are physical assumptions.
-/

set_option autoImplicit false

namespace Aperture

open Finset
noncomputable section

variable {I : Type*} [Fintype I]

def signal (t m : I → ℝ) (x : ℝ) : ℝ := ∑ i, max (x - t i) 0 * m i
def enclosed (t m : I → ℝ) (x : ℝ) : ℝ := ∑ i, if t i ≤ x then m i else 0

/-- The same observations bracket a held mass, even with matter between
apertures. The kernel weights the excess rest density after matching all
ordinary contributions. The result concerns positive excesses. -/
theorem mass_bracket (t m : I → ℝ) (a b : ℝ) (pos : ∀ i, 0 ≤ m i) (ab : a < b) :
    enclosed t m a ≤ (signal t m b - signal t m a) / (b - a) ∧
    (signal t m b - signal t m a) / (b - a) ≤ enclosed t m b := by
  rw [le_div_iff₀ (sub_pos.mpr ab), div_le_iff₀ (sub_pos.mpr ab)]
  unfold signal enclosed
  rw [← sum_sub_distrib, sum_mul, sum_mul]
  constructor
  · apply sum_le_sum
    intro i _
    by_cases h : t i ≤ a
    · rw [if_pos h, max_eq_left (sub_nonneg.mpr h),
          max_eq_left (sub_nonneg.mpr (h.trans ab.le))]
      exact le_of_eq (by ring)
    · rw [if_neg h, zero_mul]
      exact sub_nonneg.mpr (mul_le_mul_of_nonneg_right
        (max_le_max (sub_le_sub_right ab.le _) le_rfl) (pos i))
  · apply sum_le_sum
    intro i _
    by_cases h : t i ≤ b
    · rw [if_pos h, max_eq_left (sub_nonneg.mpr h)]
      linear_combination mul_le_mul_of_nonneg_right (le_max_left (a - t i) 0) (pos i)
    · have ha : a ≤ t i := ab.le.trans (le_of_not_ge h)
      rw [if_neg h, max_eq_right (sub_nonpos.mpr ha),
          max_eq_right (sub_nonpos.mpr (le_of_not_ge h))]
      simp

/-- With a constant shell mass per unit radius w between r and 4r
the two inner moments q, k cancel from the three measured fractions.
Radii are in units of the first one. -/
theorem area_speed (f₁ f₂ f₄ q k w : ℝ)
    (one : f₁ = 2 * w / 3 + q + k)
    (two : 8 * f₂ = 16 * w / 3 + 4 * q + k)
    (four : 64 * f₄ = 128 * w / 3 + 16 * q + k) :
    w = 3 * (16 * f₄ - 10 * f₂ + f₁) / 14 := by
  linear_combination -3 / 56 * (four - 5 * two + 4 * one)

/-- Information price on a uniform finite reference. The controls must
annihilate D-S. The independently obtained total residual variance V and
mean squared tangent F include all noise and all admitted readings. -/
theorem information (D S u : I → ℝ) (b F V j : ℝ) [Nonempty I]
    (matched : ∑ i, u i * (D i - S i) = 0)
    (variation : Fintype.card I * j = b * ∑ i, u i * D i)
    (response : ∑ i, u i ^ 2 = Fintype.card I * F)
    (price : ∑ i, S i ^ 2 = Fintype.card I * V) :
    j^2 ≤ b^2 * F * V := by
  simp only [mul_sub, sum_sub_distrib] at matched
  rw [sub_eq_zero.mp matched] at variation
  have c := sum_mul_sq_le_sq_mul_sq univ u S
  rw [response, price] at c
  have h : 0 < (Fintype.card I : ℝ) := by exact_mod_cast Fintype.card_pos
  apply (mul_le_mul_iff_right₀ (sq_pos_of_pos h)).mp
  calc
    _ = b^2 * (∑ i, u i * S i)^2 := by rw [← mul_pow, variation, mul_pow]
    _ ≤ b^2 * (Fintype.card I * F * (Fintype.card I * V)) :=
      mul_le_mul_of_nonneg_left c (sq_nonneg b)
    _ = _ := by ring

/-- For signs priced at one quarter bit, 16 b V counts only their
entropy, giving their positions away for free. The local capacity at
R = 2r is a hypothesis. No de Sitter temperature or spacing enters. -/
theorem sign_budget (b F V j G π r : ℝ)
    (hb : 0 < b) (hF : 0 ≤ F) (hg : 0 < G)
    (capacity : 16 * b * V * G ≤ 4 * π * r^2)
    (response : j^2 ≤ b^2 * F * V) :
    4 * G * j^2 ≤ π * b * F * r^2 := by
  linear_combination 4 * G * response + b * F / 4 * capacity

/-- At R=2r positivity of the source implies the lower aperture charge
in 'inner'. The conclusion bounds the mass in squared Planck units. -/
theorem mass_budget (b F j G π r μ : ℝ)
    (hg : 0 < G) (hp : 0 < π) (hr : 0 < r) (hm : 0 ≤ μ)
    (inner : 3 * π * r * μ ≤ 2 * G * j)
    (budget : 4 * G * j^2 ≤ π * b * F * r^2) :
    9 * π * μ^2 ≤ b * G * F := by
  have s : (3 * π * r * μ)^2 ≤ (2 * G * j)^2 :=
    pow_le_pow_left₀ (by positivity) inner 2
  apply (mul_le_mul_iff_right₀ (show 0 < π * r^2 by positivity)).mp
  linear_combination s + G * budget

/-- The secant lower endpoint supplies the premise of 'mass_budget'. -/
theorem inner_charge (t m : I → ℝ) (r j G π : ℝ)
    (pos : ∀ i, 0 ≤ m i) (hr : 0 < r) (hp : 0 < π)
    (survey : π * signal t m ((2*r)^2) = G * (2*r) * j) :
    3 * π * r * enclosed t m (r^2) ≤ 2 * G * j := by
  have ab : r^2 < (2*r)^2 := by nlinarith
  have a := (le_div_iff₀ (sub_pos.mpr ab)).mp (mass_bracket t m _ _ pos ab).1
  have h : 0 ≤ signal t m (r^2) :=
    sum_nonneg (fun i _ => mul_nonneg (le_max_right _ _) (pos i))
  apply (mul_le_mul_iff_right₀ hr).mp
  linear_combination π * a + π * h + survey

assert_no_sorry mass_bracket
assert_no_sorry area_speed
assert_no_sorry information
assert_no_sorry sign_budget
assert_no_sorry mass_budget
assert_no_sorry inner_charge
#print axioms mass_bracket
#print axioms area_speed
#print axioms information
#print axioms sign_budget
#print axioms mass_budget
#print axioms inner_charge

end
end Aperture
