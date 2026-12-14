import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! An ordered finite survey. Each shell has its own normalized weights.
The response kernel and pressure condition must be supplied independently. -/

namespace ReciprocalSeam.EqualShells

open Finset

variable {α β : Type}

theorem below_outer_mean (outer : Finset β) (v y : β → ℝ)
    (hv : ∀ j ∈ outer, 0 ≤ v j) (unit : ∑ j ∈ outer, v j = 1)
    {x : ℝ} (order : ∀ j ∈ outer, x ≤ y j) :
    x ≤ ∑ j ∈ outer, v j * y j := by
  calc
    x = ∑ j ∈ outer, v j * x := by rw [← sum_mul, unit, one_mul]
    _ ≤ _ := sum_le_sum fun j hj =>
      mul_le_mul_of_nonneg_left (order j hj) (hv j hj)

/-- An upper bound on the mass at every inner sample and a positive
normalized measure are sufficient. The case of identical means is exact. -/
theorem response_interval (s : Finset α) (w m k : α → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (unit : ∑ i ∈ s, w i = 1)
    {b a K d : ℝ} (upper : ∀ i ∈ s, m i ≤ b)
    (bounds : ∀ i ∈ s, 0 ≤ k i ∧ k i ≤ K)
    (mass : ∑ i ∈ s, w i * m i = a)
    (gain : ∑ i ∈ s, w i * k i = d) :
    0 ≤ b*d - ∑ i ∈ s, w i*k i*m i ∧
      b*d - ∑ i ∈ s, w i*k i*m i ≤ K*(b-a) := by
  have h : b*d - ∑ i ∈ s, w i*k i*m i =
      ∑ i ∈ s, w i*k i*(b-m i) := by
    simp only [mul_sub, sum_sub_distrib, ← sum_mul, gain]
    ring
  rw [h]
  constructor
  · exact sum_nonneg fun i hi => mul_nonneg
      (mul_nonneg (hw i hi) (bounds i hi).1) (sub_nonneg.mpr (upper i hi))
  · calc
      _ ≤ ∑ i ∈ s, K*(w i*(b-m i)) := by
        apply sum_le_sum
        intro i hi
        have hle := mul_le_mul_of_nonneg_right
          (mul_le_mul_of_nonneg_left (bounds i hi).2 (hw i hi))
          (sub_nonneg.mpr (upper i hi))
        linarith
      _ = _ := by
        rw [← mul_sum]
        simp only [mul_sub, sum_sub_distrib, ← sum_mul, unit, one_mul, mass]

theorem two_rates {a b o i : ℝ} (h : a = 60*o + 48*i)
    (k : b = 108*o + 48*i) :
    b - a = 48*o ∧ (a = b ↔ o = 0) ∧ (o = 0 → b = 48*i) := by
  constructor
  · linarith
  constructor
  · constructor <;> intro <;> linarith
  · intro
    linarith

/-- With positive weights, equality of means fixes the mass at each
inner sample. Apply below_outer_mean to get the pointwise bound. -/
theorem point_mass (s : Finset α) (w m : α → ℝ) (hw : ∀ i ∈ s, 0 < w i)
    (unit : ∑ i ∈ s, w i = 1) {b : ℝ} (upper : ∀ i ∈ s, m i ≤ b)
    (mass : ∑ i ∈ s, w i * m i = b) (i : α) (hi : i ∈ s) :
    m i = b := by
  have hn : ∀ j ∈ s, 0 ≤ w j * (b - m j) := fun j hj =>
    mul_nonneg (hw j hj).le (sub_nonneg.mpr (upper j hj))
  have he : ∑ j ∈ s, w j * (b - m j) = 0 := by
    simp only [mul_sub, sum_sub_distrib, ← sum_mul, unit, mass, one_mul, sub_self]
  have hx := single_le_sum hn hi
  rw [he] at hx
  by_contra h
  exact (mul_pos (hw i hi) (sub_pos.mpr ((upper i hi).lt_of_ne h))).not_ge hx

/-- Recover the two release slopes from the pressure-free radial
balance at the mass fixed by the mean comparison. -/
theorem two_releases {x y f g b p q : ℝ} (pos : 0 < x) (twice : y = 2*x)
    (inner : f = b / x^2 + x*p) (outer : g = b / y^2 + y*q)
    (pi0 : p = 0) (po0 : q = 0) :
    f = 4*g := by
  rw [inner, outer, twice, pi0, po0]
  field_simp
  all_goals ring

assert_no_sorry below_outer_mean
assert_no_sorry response_interval
assert_no_sorry two_rates
assert_no_sorry point_mass
assert_no_sorry two_releases

end ReciprocalSeam.EqualShells
