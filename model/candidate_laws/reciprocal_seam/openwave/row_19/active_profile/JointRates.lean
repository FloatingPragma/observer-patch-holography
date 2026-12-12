import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Util.AssertNoSorry

/-!
Count prefix-aligned marks and phase coincidences. The fresh response
law and a fixed trigger probability under source variation are explicit.
-/

set_option autoImplicit false

namespace JointRates

open Finset

/-- Distinct herald indices identifiable from either the radial channel or
both complementary ones. Assumes three synchronized prefix books. -/
theorem recoverable (r u v : ℕ) :
    range r ∪ (range u ∩ range v) = range (max r (min u v)) := by
  ext i
  simp only [mem_union, mem_inter, mem_range, lt_max_iff, lt_min_iff]

/-- Demanding all three entries before counting a record. -/
theorem complete (r u v : ℕ) :
    range r ∩ range u ∩ range v = range (min (min r u) v) := by
  ext i
  simp only [mem_inter, mem_range, lt_min_iff]

/-- Multiplying two channel rates and averaging the two propagation
directions differs from a count of number-current carriers at any motion. -/
theorem current_gap (g b : ℝ) (clock : g^2*(1-b^2)=1) :
    (g*(1+b)*(g*(1-b/2))+g*(1-b)*(g*(1+b/2)))/2 - g =
       (g-1)^2/2 := by
  linear_combination clock / 2

/-- The first variation of entropy on a gated alphabet for which every
successful trial receives a new word. The no-contact outcome has zero
variation. The constant part of all the log prices cancels. -/
theorem gated_entropy {I : Type*} [Fintype I] (d k : I → ℝ) (p cost : ℝ)
    (mass : ∑ i, d i = 0) :
    ∑ i, p * d i * (k i + cost) = p * ∑ i, d i * k i := by
  have price (i : I) : p*d i*(k i + cost) =
      p*(d i*k i) + p*(d i*cost) := by rw [mul_add, mul_assoc, mul_assoc]
  simp only [price, sum_add_distrib, ← mul_sum, ← sum_mul, mass,
    zero_mul, mul_zero, add_zero]

/-- Independent phase gates count ordered pairs of admitted phases.
Each weight can also stand for a simultaneous conditional expectation. -/
theorem gates {I J : Type*} [Fintype I] [Fintype J]
    (a : I → ℝ) (b : J → ℝ) (s : ℝ) :
    ∑ i, ∑ j, (a i * b j) * s = (∑ i, a i) * (∑ j, b j) * s := by
  simp only [← sum_mul, ← mul_sum]

assert_no_sorry recoverable
assert_no_sorry complete
assert_no_sorry current_gap
assert_no_sorry gated_entropy
assert_no_sorry gates
#print axioms recoverable
#print axioms complete
#print axioms current_gap
#print axioms gated_entropy
#print axioms gates

end JointRates
