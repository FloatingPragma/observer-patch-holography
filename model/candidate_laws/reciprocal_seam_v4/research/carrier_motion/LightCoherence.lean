import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.LightCoherence
open Finset

/-- Real and imaginary parts of two amplitudes in the common
electric chart. The balanced ports carry x + i y and i x + y. -/
theorem difference (a b c d : ℝ) :
    ((a-d)^2+(b+c)^2)/2 - ((c-b)^2+(a+d)^2)/2 = -2*(a*d-b*c) := by
  ring

theorem quarter (a b c d : ℝ) :
    ((a+c)^2+(b+d)^2)/2 - ((a-c)^2+(b-d)^2)/2 = 2*(a*c+b*d) := by
  ring

theorem spare (x y c s : ℝ) :
    -2*(s*x+c*y) = c*(-2*y)-s*(2*x) := by ring

theorem erase (x y : ℝ) : (x+y + (x-y))/2 = x := by ring

/-- Traversing the same edge in either direction interchanges the
two labels and changes the electric shift by the divergence increment. -/
theorem flux (f a b : ℝ) : f+(b-a)+(a-b)=f := by ring

/-- A vector on a limited set of terminal alternatives. -/
theorem one (x : Fin 9 → ℝ) (s : Finset (Fin 9))
    (h : ∀ i, i ∉ s → x i = 0) (k : ℝ) (hs : (s.card : ℝ) ≤ k) :
    (∑ i, x i)^2 ≤ k * ∑ i, x i^2 := by
  have a : (∑ i ∈ s, x i) = ∑ i, x i :=
    sum_subset (subset_univ s) (fun i _ hi => h i hi)
  have b : (∑ i ∈ s, x i^2) = ∑ i, x i^2 :=
    sum_subset (subset_univ s) (fun i _ hi => by rw [h i hi]; ring)
  rw [← a, ← b]
  have cs := sum_mul_sq_le_sq_mul_sq s (fun _ => (1 : ℝ)) x
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one] at cs
  apply le_trans cs
  exact mul_le_mul_of_nonneg_right hs (sum_nonneg fun i _ => sq_nonneg (x i))

/-- For a mixture allow a different support in every term.
x records absolute amplitudes after division by the row norm.
The triangle bound and normalization hold for their Gram matrix. -/
theorem mixture {α : Type} [Fintype α] (x : α → Fin 9 → ℝ)
    (s : α → Finset (Fin 9)) (m : Fin 9 → Fin 9 → ℝ)
    (h : ∀ a i, i ∉ s a → x a i = 0)
    (k : ℝ) (hs : ∀ a, ((s a).card : ℝ) ≤ k)
    (tri : ∀ i j, m i j ≤ ∑ a, x a i * x a j)
    (diag : ∀ i, ∑ a, x a i^2 = 1) :
    (∑ i, ∑ j, m i j) ≤ 9*k := by
  calc
    _ ≤ ∑ i, ∑ j, ∑ a, x a i * x a j :=
      sum_le_sum fun i _ => sum_le_sum fun j _ => tri i j
    _ = ∑ a, (∑ i, x a i)^2 := by
      simp_rw [show ∀ i, (∑ j, ∑ a, x a i * x a j) =
        ∑ a, ∑ j, x a i * x a j from fun _ => sum_comm]
      rw [sum_comm]
      simp_rw [sq, sum_mul, mul_sum]
    _ ≤ ∑ a, k * ∑ i, x a i^2 :=
      sum_le_sum fun a _ => one (x a) (s a) (h a) k (hs a)
    _ = 9*k := by
      rw [← mul_sum, sum_comm]
      simp [diag, mul_comm]

/-- A bounded test has every entry bounded by one in modulus.
The error contribution at row i is the sum of nine real parts. -/
theorem score (e : Fin 8 → Fin 9 → Fin 9 → ℝ) (d o : ℝ)
    (entry : ∀ b i j, |e b i j| ≤ if j = i then d else o) :
    |∑ b, ∑ i, ∑ j, e b i j| ≤ 72*(d+8*o) := by
  have row : ∀ b i, |∑ j, e b i j| ≤ d+8*o := by
    intro b i
    calc
      _ ≤ ∑ j, |e b i j| := abs_sum_le_sum_abs ..
      _ ≤ ∑ j : Fin 9, (if j = i then d else o) := sum_le_sum fun j _ => entry b i j
      _ = ∑ j : Fin 9, ((if j = i then d-o else 0) + o) := by
        apply sum_congr rfl
        intro j _
        by_cases h : j=i <;> simp [h]
      _ = d+8*o := by
        rw [sum_add_distrib]
        simp
        ring
  calc
    _ ≤ ∑ b, |∑ i, ∑ j, e b i j| := abs_sum_le_sum_abs ..
    _ ≤ ∑ _b : Fin 8, ∑ _i : Fin 9, (d+8*o) := by
      apply sum_le_sum
      intro b _
      exact (abs_sum_le_sum_abs ..).trans (sum_le_sum fun i _ => row b i)
    _ = 72*(d+8*o) := by
      simp
      ring

assert_no_sorry score
assert_no_sorry difference
assert_no_sorry quarter
assert_no_sorry spare
assert_no_sorry erase
assert_no_sorry flux
assert_no_sorry one
assert_no_sorry mixture

end ReciprocalSeamV4.LightCoherence
