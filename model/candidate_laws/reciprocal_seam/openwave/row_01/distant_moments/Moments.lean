import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A finite receiver test on arbitrary real impulses. The array of
moments and the match of the parent response are separate hypotheses. -/

namespace ReciprocalSeam.Distant

open Finset

/-- An endpoint test using the four reconstructed moments. Correlations
between different impulses do not enter this marginal implication. -/
theorem endpoints {ι : Type*} (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (d : ℝ)
    (obs : (∑ i ∈ s, p i * x i ^ 4) -
      2 * d * (∑ i ∈ s, p i * x i ^ 3) +
      d ^ 2 * (∑ i ∈ s, p i * x i ^ 2) = 0) :
    ∀ i ∈ s, x i = 0 ∨ x i = d := by
  have h : ∑ i ∈ s, p i * (x i * (x i - d)) ^ 2 = 0 := by
    rw [Finset.mul_sum, Finset.mul_sum] at obs
    rw [← Finset.sum_sub_distrib, ← Finset.sum_add_distrib] at obs
    refine Eq.trans (Finset.sum_congr rfl ?_) obs
    intro i _
    ring
  have nn : ∀ i ∈ s, 0 ≤ p i * (x i * (x i - d)) ^ 2 :=
    fun i hi => mul_nonneg (hp i hi).le (sq_nonneg _)
  intro i hi
  have hz := (Finset.sum_eq_zero_iff_of_nonneg nn).mp h i hi
  have y := (mul_eq_zero.mp hz).resolve_left (hp i hi).ne'
  have q : x i * (x i - d) = 0 := by nlinarith [sq_nonneg (x i * (x i - d))]
  exact (mul_eq_zero.mp q).imp_right sub_eq_zero.mp

/-- Given the same parent, the complementary reading follows. -/
theorem pair (a b D : ℝ) (h : a + b = D) (e : a = 0 ∨ a = D) :
    (a = 0 ∧ b = D) ∨ (a = D ∧ b = 0) := by
  rcases e with e | e
  · exact Or.inl ⟨e, by linarith⟩
  · exact Or.inr ⟨e, by linarith⟩

/-- At first arrival the two incoming contacts are independent fair
copies with fixed readings u and v. Cancel the known positive gains. -/
theorem first_arrival (a b u v : ℝ) (ha : 0 < a) (hb : 0 < b)
    (reading : ((a ^ 2 + b ^ 2) * (u - v) ^ 2) * (a+b)^2 =
      ((a+b) * (u+v))^2 * (a^2 + b^2)) : u = 0 ∨ v = 0 := by
  have z : (4 * (a^2 + b^2) * (a+b)^2) * (u*v) = 0 := by
    calc
      _ = ((a+b) * (u+v))^2 * (a^2 + b^2) -
          ((a ^ 2 + b ^ 2) * (u - v) ^ 2) * (a+b)^2 := by ring
      _ = 0 := sub_eq_zero.mpr reading.symm
  have h1 : 0 < 4 * (a^2 + b^2) * (a+b)^2 :=
    mul_pos (mul_pos (by norm_num) (add_pos (pow_pos ha _) (pow_pos hb _)))
      (pow_pos (add_pos ha hb) _)
  exact mul_eq_zero.mp ((mul_eq_zero.mp z).resolve_left h1.ne')

assert_no_sorry endpoints
assert_no_sorry pair
assert_no_sorry first_arrival
end ReciprocalSeam.Distant
