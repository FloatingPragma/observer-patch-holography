import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Max
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.Dimension.Finite
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite overlap test. The physical identification with a Noether charge
is a hypothesis. The argument generalizes the three-row test in CapRank.
In the application use r = 4 for a common rest normal, 10 for arbitrary
boost generators. All perturbations must be enclosed in the common region. -/
namespace ReciprocalSeam.Boost
open Finset
variable {n r : ℕ}

abbrev Vec (k : ℕ) := Fin k → ℝ
abbrev Table (k : ℕ) := Fin k → Vec k

noncomputable def response (observer source : Fin n → Vec r) : Table n :=
  fun i j => ∑ k, observer i k * source j k

/-- More perturbations than charge coordinates give a common dependency,
even when the entries and the gains have not been identified. -/
theorem dependency (hn : r < n) (u v : Fin n → Vec r) :
    ∃ x : Vec n, (∃ j, x j ≠ 0) ∧ ∀ i, ∑ j, response u v i j * x j = 0 := by
  by_contra fail
  have indep : LinearIndependent ℝ v := by
    refine Fintype.linearIndependent_iff.mpr ?_
    intro x hx k
    by_contra hk
    apply fail
    refine ⟨x, ⟨k,hk⟩, ?_⟩
    intro i
    simp only [response, sum_mul]
    rw [sum_comm]
    apply sum_eq_zero
    intro a _
    have h := congrFun hx a
    simp [sum_apply] at h
    calc
      _ = u i a * ∑ j, x j * v j a := by
        rw [mul_sum]
        apply sum_congr rfl
        intro j _
        ring
      _ = 0 := by rw [h, mul_zero]
  have bad := indep.fintype_card_le_finrank
  simp [Vec] at bad
  exact (not_le_of_gt hn) bad

/-- Validate any measured matrix S with exact rational left inverse D.
The row error includes the measurement and the candidate physical error. -/
theorem excludes (hn : r < n) (S D : Table n) (e : ℝ)
    (inv : ∀ i j, ∑ k, D i k * S k j = if i=j then 1 else 0)
    (small : ∀ i, (∑ j, |D i j|) * e < 1) :
    ¬ ∃ u v : Fin n → Vec r, ∀ i, ∑ j, |S i j - response u v i j| ≤ e := by
  rintro ⟨u,v,err⟩
  obtain ⟨x, ⟨a,ha⟩, hx⟩ := dependency hn u v
  haveI : Nonempty (Fin n) := ⟨a⟩
  obtain ⟨i,_,hi⟩ := exists_max_image univ (fun j => |x j|) univ_nonempty
  have bound (j : Fin n) : |x j| ≤ |x i| := hi j (mem_univ _)
  have pos := lt_of_lt_of_le (abs_pos.mpr ha) (bound a)
  have row_bound (T : Table n) (y : Vec n) (b : ℝ)
      (h : ∀ j, |y j| ≤ b) (k : Fin n) :
      |∑ j, T k j * y j| ≤ (∑ j, |T k j|)*b := by
    rw [sum_mul]
    apply (abs_sum_le_sum_abs _ _).trans
    apply sum_le_sum
    intro j _
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left (h j) (abs_nonneg _)
  have est (k : Fin n) : |∑ j, S k j * x j| ≤ e * |x i| := by
    have h := row_bound (fun k j => S k j - response u v k j) x _ bound k
    simp only [sub_mul, sum_sub_distrib, hx, sub_zero] at h
    exact h.trans (mul_le_mul_of_nonneg_right (err k) (abs_nonneg _))
  have rhs := row_bound D (fun k => ∑ j, S k j * x j) _ est i
  have eq : ∑ k, D i k * (∑ j, S k j * x j) = x i := by
    simp only [mul_sum, ← mul_assoc]
    rw [sum_comm]
    simp [← sum_mul, inv]
  rw [eq] at rhs
  linarith only [rhs, mul_lt_mul_of_pos_right (small i) pos]

/-- Reciprocal lapse with unknown source strengths and receiver gains. -/
theorem reciprocal (a b c d q : ℝ) :
    (a*d*q)*(b*c*q) = (a*c)*(b*d)*q^2 := by ring

assert_no_sorry dependency
assert_no_sorry excludes
assert_no_sorry reciprocal
end ReciprocalSeam.Boost

namespace ReciprocalSeam.Boost
/-- Three unit directions. The supplied inequality is the nonnegative
square of n₁+n₃−2a n₂ after taking their scalar products. -/
theorem third_lapse {a p q r : ℝ} (ha : 0 ≤ a) (hp : a ≤ p) (hq : a ≤ q)
    (gram : 0 ≤ 2 + 2*r + 4*a^2 - 4*a*(p+q)) :
    2*a^2-1 ≤ r := by
  linarith [mul_le_mul_of_nonneg_left hp ha, mul_le_mul_of_nonneg_left hq ha]
assert_no_sorry third_lapse
end ReciprocalSeam.Boost
