import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Multiset
import Mathlib.Algebra.Polynomial.Eval.Coeff
import Mathlib.RingTheory.IntegralClosure.IsIntegral.Defs
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Conjugates

private theorem unit_product (s : Multiset ℝ) (hb : ∀ y ∈ s, 0 ≤ y ∧ y ≤ 1) :
    0 ≤ s.prod ∧ s.prod ≤ 1 := by
  induction s using Multiset.induction_on with
  | empty => simp
  | @cons a s ih =>
    obtain ⟨ha, h'⟩ := hb a (Multiset.mem_cons_self _ _)
    obtain ⟨hp, hq⟩ := ih fun y hy => hb y (Multiset.mem_cons_of_mem hy)
    rw [Multiset.prod_cons]
    exact ⟨mul_nonneg ha hp, mul_le_one₀ h' hp hq⟩

/-- The absolute product of these conjugates cannot be a nonzero integer. -/
theorem no_integer_norm {x : ℝ} {s : Multiset ℝ} (hpos : 0 < x) (hlt : x < 1)
    (hx : x ∈ s) (hb : ∀ y ∈ s, 0 ≤ y ∧ y ≤ 1)
    {z : ℤ} (hne : z ≠ 0) (hnorm : |(z : ℝ)| = |s.prod|) : False := by
  obtain ⟨t, rfl⟩ := Multiset.exists_cons_of_mem hx
  obtain ⟨hp, hq⟩ := unit_product t fun y hy => hb y (Multiset.mem_cons_of_mem hy)
  rw [Multiset.prod_cons, abs_of_nonneg (mul_nonneg hpos.le hp)] at hnorm
  have lower : (1 : ℝ) ≤ |(z : ℝ)| := by exact_mod_cast Int.one_le_abs hne
  rw [hnorm] at lower
  exact (not_lt_of_ge lower) ((mul_le_of_le_one_right hpos.le hq).trans_lt hlt)

open Polynomial

private theorem abs_factors (s : Multiset ℝ) :
    |((s.map fun a => (X - C a : ℝ[X])).prod).eval 0| = |s.prod| := by
  induction s using Multiset.induction_on with
  | empty => simp
  | @cons a s ih => simp only [Multiset.map_cons, Multiset.prod_cons, eval_mul,
      eval_sub, eval_X, eval_C, zero_sub, abs_mul, abs_neg, ih]

/-- Supply the monic factorization of a putative integral minimal polynomial.
For a nonzero eigenvalue its minimal polynomial has nonzero constant term. -/
theorem not_integral {x : ℝ} (hpos : 0 < x) (hlt : x < 1)
    (split : IsIntegral ℤ x → ∃ (p : ℤ[X]) (s : Multiset ℝ),
      p.coeff 0 ≠ 0 ∧ x ∈ s ∧ (∀ y ∈ s, 0 ≤ y ∧ y ≤ 1) ∧
      p.map (algebraMap ℤ ℝ) = (s.map fun a => X - C a).prod) :
    ¬ IsIntegral ℤ x := by
  intro hi
  obtain ⟨p, s, hne, hx, hb, he⟩ := split hi
  apply no_integer_norm hpos hlt hx hb hne
  rw [← abs_factors, ← coeff_zero_eq_eval_zero, ← he, coeff_map]
  rfl

assert_no_sorry no_integer_norm
assert_no_sorry not_integral
end ReciprocalSeam.Conjugates
