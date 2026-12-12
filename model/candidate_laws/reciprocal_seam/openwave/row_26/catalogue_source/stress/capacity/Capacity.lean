import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Maximum output entropy with fixed residue masses. The finite channel
has one row per residue, a column for each position within that residue.
This makes no identification of capacity with a spatial area. -/
namespace ReciprocalSeam.CatalogueSource.Capacity
set_option autoImplicit false
variable {I R : Type*} [Fintype I] [Fintype R]

theorem fibre (p : I → ℝ) (q : ℝ) (hp : ∀ i, 0 < p i) (hq : 0 < q)
    (mass : ∑ i, p i = ∑ _i : I, q) :
    ∑ i, p i * (-Real.log (p i)) ≤ ∑ _i : I, q * (-Real.log q) := by
  have h (i : I) : p i * Real.log q - p i * Real.log (p i) ≤ q - p i := by
    have a := Real.log_le_sub_one_of_pos (div_pos hq (hp i))
    rw [Real.log_div hq.ne' (hp i).ne'] at a
    have b := mul_le_mul_of_nonneg_left a (hp i).le
    rw [mul_sub, mul_sub, mul_one, mul_comm (p i) (_ / _), div_mul_cancel₀ _ (hp i).ne'] at b
    exact b
  have m := Finset.sum_le_sum (s := Finset.univ) (fun i _ => h i)
  simp only [Finset.sum_sub_distrib, ← Finset.sum_mul, mass] at m
  simp only [mul_neg, Finset.sum_neg_distrib, ← Finset.sum_mul]
  linarith

theorem upper (p : R → I → ℝ) (q : R → ℝ) (noise : ℝ)
    (hp : ∀ r i, 0 < p r i) (hq : ∀ r, 0 < q r)
    (mass : ∀ r, ∑ i, p r i = ∑ _i : I, q r) :
    (∑ r, ∑ i, p r i * (-Real.log (p r i))) - noise ≤
    (∑ r, ∑ _i : I, q r * (-Real.log (q r))) - noise := by
  apply sub_le_sub_right
  exact Finset.sum_le_sum (fun r _ => fibre (p r) (q r) (hp r) (hq r) (mass r))

/-- In a residue fibre each column of the translated channel is a
permutation of the input noise masses. Average over all messages. -/
theorem attainable (p : I → ℝ) (order : I → Equiv.Perm I) (a : ℝ) (i : I) :
    ∑ j, a * p (order i j) = a * ∑ k, p k := by
  rw [← Finset.mul_sum, Equiv.sum_comp (order i)]

theorem frozen (p v : R → I → ℝ) (q : R → ℝ)
    (mass : ∀ r, ∑ i, v r i = 0) :
    (∑ r, ∑ i, v r i * (-Real.log (p r i))) +
    (∑ r, ∑ i, v r i * (Real.log (p r i) - Real.log (q r))) = 0 := by
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_eq_zero
  intro r _
  simp only [mul_neg, Finset.sum_neg_distrib, mul_sub, Finset.sum_sub_distrib,
    ← Finset.sum_mul, mass, zero_mul, sub_zero, neg_add_cancel]

assert_no_sorry fibre
assert_no_sorry upper
assert_no_sorry attainable
assert_no_sorry frozen
end ReciprocalSeam.CatalogueSource.Capacity
