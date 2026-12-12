import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Max
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.Dimension.Finite
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Three enclosing surveys and three changes to a shared compact source.
The geometric reading and its experimental errors are separate inputs.
The matrix test permits arbitrary radial weights and signed source moments.
-/

namespace OPH.CapRank
set_option autoImplicit false
open Finset

abbrev Vec := Fin 3 → ℝ
abbrev Table := Fin 3 → Vec

noncomputable def law (A B M I : Vec) : Table :=
  fun i j => A i * M j + B i * I j

noncomputable def row (S : Table) (i : Fin 3) : ℝ := ∑ j, |S i j|

noncomputable def residual (D S : Table) : Table :=
  fun i j => (if i = j then 1 else 0) - ∑ k, D i k * S k j

/-- Three columns carried by just two source moments have a nonzero
annihilating combination, even when the two radial weights are unknown. -/
theorem singular (A B M I : Vec) :
    ∃ x : Vec, (∃ j, x j ≠ 0) ∧ ∀ i, ∑ j, law A B M I i j * x j = 0 := by
  let v : Fin 3 → Fin 2 → ℝ := fun j k => if k = 0 then M j else I j
  by_contra h
  have indep : LinearIndependent ℝ v := by
    refine Fintype.linearIndependent_iff.mpr ?_
    intro x hx k
    by_contra hk
    apply h
    refine ⟨x, ⟨k,hk⟩, ?_⟩
    intro i
    have hm := congrFun hx 0
    have hi := congrFun hx 1
    simp [v, Finset.sum_apply] at hm hi
    calc
      _ = A i * (∑ j, x j * M j) + B i * (∑ j, x j * I j) := by
        rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
        apply Finset.sum_congr rfl
        intro j _
        unfold law
        ring
      _ = 0 := by rw [hm, hi]; ring
  have bad := indep.fintype_card_le_finrank
  simp at bad

private theorem row_bound (S : Table) (v : Vec) (a : ℝ)
    (hv : ∀ j, |v j| ≤ a) (i : Fin 3) :
    |∑ j, S i j * v j| ≤ row S i * a := by
  unfold row
  rw [Finset.sum_mul]
  apply (abs_sum_le_sum_abs _ _).trans
  apply Finset.sum_le_sum
  intro j _
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (hv j) (abs_nonneg _)

private theorem split (D S : Table) (x : Vec) (i : Fin 3) :
    ∑ j, residual D S i j * x j = x i - ∑ k, D i k * (∑ j, S k j * x j) := by
  simp only [residual, sub_mul, Finset.sum_sub_distrib, ite_mul, zero_mul, one_mul,
    Finset.sum_ite_eq, Finset.mem_univ, if_true, Finset.sum_mul]
  congr 1
  rw [Finset.sum_comm]
  simp [Finset.mul_sum, mul_assoc]

/-- A left inverse with a checked residual excludes *every* two-moment
law inside the row error budget. No exact inverse or determinant is needed. -/
theorem excludes_rows (S D : Table) (e : ℝ)
    (small : ∀ i, row (residual D S) i + row D i * e < 1) :
    ¬ ∃ A B M I : Vec, ∀ k, ∑ j, |S k j - law A B M I k j| ≤ e := by
  rintro ⟨A,B,M,I,err⟩
  obtain ⟨x, ⟨k,hk⟩, hx⟩ := singular A B M I
  obtain ⟨i,_,hi⟩ := Finset.exists_max_image Finset.univ
    (fun j => |x j|) Finset.univ_nonempty
  have bound (j : Fin 3) : |x j| ≤ |x i| := hi j (Finset.mem_univ _)
  have pos := lt_of_lt_of_le (abs_pos.mpr hk) (bound k)
  have smallx (r : Fin 3) : |∑ j, S r j * x j| ≤ e * |x i| := by
    have h := row_bound (fun r j => S r j - law A B M I r j) x _ bound r
    simp only [sub_mul, Finset.sum_sub_distrib, hx, sub_zero] at h
    exact h.trans (mul_le_mul_of_nonneg_right (err r) (abs_nonneg _))
  have lhs := row_bound (residual D S) x _ bound i
  have rhs := row_bound D (fun r => ∑ j, S r j * x j) _ smallx i
  rw [split] at lhs
  have total := abs_add_le (x i - ∑ r, D i r * (∑ j, S r j * x j))
    (∑ r, D i r * (∑ j, S r j * x j))
  rw [sub_add_cancel] at total
  linarith only [total, lhs, rhs, mul_lt_mul_of_pos_right (small i) pos]

/-- Practical constant-tolerance witness. The measured residual and
candidate inverse have maximum absolute row sums at most r and d. -/
theorem excludes_entries (S D : Table) (δ r d : ℝ) (nonneg : 0 ≤ δ)
    (res : ∀ i, row (residual D S) i ≤ r)
    (norm : ∀ i, row D i ≤ d)
    (small : r + 3*δ*d < 1) :
    ¬ ∃ A B M I : Vec, ∀ i j, |S i j - law A B M I i j| ≤ δ := by
  rintro ⟨A,B,M,I,err⟩
  apply excludes_rows S D (3*δ)
  · intro i
    linarith only [res i, mul_le_mul_of_nonneg_right (norm i)
      (show 0 ≤ 3*δ by linarith), small]
  · refine ⟨A,B,M,I,?_⟩
    intro i
    have h := Finset.sum_le_sum (s := Finset.univ) (fun j _ => err i j)
    simpa using h

/-- Subtract the two radius-weighted readings to remove the common
second moment. A measured increase above twice the error on a nonnegative
inner signal forces a positive mass contrast. -/
theorem mass_contrast (a b M I sa sb ea eb δ : ℝ)
    (ha : 0 < a) (hab : a < b)
    (inner : sa = (a^2*M-I)/a + ea) (outer : sb = (b^2*M-I)/b + eb)
    (hin : |ea| ≤ δ) (hout : |eb| ≤ δ)
    (base : 2*δ ≤ sa+2*δ) (rise : sa+2*δ < sb) :
    0 < (b*sb-a*sa-(a+b)*δ)/(b^2-a^2) ∧
    (b*sb-a*sa-(a+b)*δ)/(b^2-a^2) ≤ M ∧ 0 < M := by
  have hb := ha.trans hab
  have hi : a*sa = a^2*M-I+a*ea := by
    rw [inner, mul_add, mul_div_cancel₀ _ ha.ne']
  have ho : b*sb = b^2*M-I+b*eb := by
    rw [outer, mul_add, mul_div_cancel₀ _ hb.ne']
  have d : 0 ≤ δ := (abs_nonneg _).trans hin
  have den : 0 < b^2-a^2 := by nlinarith
  have num : 0 < b*sb-a*sa-(a+b)*δ := by
    have hp : 0 ≤ sa+δ := by linarith
    linarith only [mul_lt_mul_of_pos_left rise hb,
      mul_nonneg (sub_nonneg.mpr hab.le) hp]
  have lower : (b*sb-a*sa-(a+b)*δ)/(b^2-a^2) ≤ M := by
    apply (div_le_iff₀ den).mpr
    linarith only [hi, ho, mul_le_mul_of_nonneg_left (abs_le.mp hin).1 ha.le,
      mul_le_mul_of_nonneg_left (abs_le.mp hout).2 hb.le]
  exact ⟨div_pos num den, lower, lt_of_lt_of_le (div_pos num den) lower⟩

assert_no_sorry singular
assert_no_sorry excludes_rows
assert_no_sorry excludes_entries
assert_no_sorry mass_contrast

end OPH.CapRank
