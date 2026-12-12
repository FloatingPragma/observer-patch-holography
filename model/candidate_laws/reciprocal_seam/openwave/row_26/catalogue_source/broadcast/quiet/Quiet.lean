import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fintype.Card
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Tests for grouped displacement amplitudes from the c5 coherent-state
expansion. The field reduction and the separation of modes are in NOTE.md. -/
namespace ReciprocalSeam.CatalogueSource.Quiet
set_option autoImplicit false

variable {ι : Type*} [DecidableEq ι]

/-- Eliminate one node by differencing consecutive moments. -/
theorem moments (z : ι → ℂ) (distinct : Function.Injective z)
    (s : Finset ι) (a : ι → ℂ)
    (zero : ∀ k : ℕ, k < s.card → ∑ j ∈ s, a j * z j ^ k = 0) :
    ∀ j ∈ s, a j = 0 := by
  induction s using Finset.induction_on generalizing a with
  | empty => simp
  | @insert i s hi ih =>
    rw [Finset.card_insert_of_notMem hi] at zero
    have vanish := ih (fun j => a j * (z j - z i)) (by
      intro k hk
      have lo := zero k (Nat.lt_succ_of_lt hk)
      have up := zero (k + 1) (Nat.succ_lt_succ hk)
      calc
        _ = ∑ j ∈ insert i s, a j * (z j - z i) * z j ^ k := by
          rw [Finset.sum_insert hi]
          simp
        _ = (∑ j ∈ insert i s, a j * z j ^ (k + 1)) -
            (∑ j ∈ insert i s, a j * z j ^ k) * z i := by
          rw [Finset.sum_mul, ← Finset.sum_sub_distrib]
          apply Finset.sum_congr rfl
          intro j _
          ring
        _ = 0 := by rw [lo, up, zero_mul, sub_zero])
    have rest : ∀ j ∈ s, a j = 0 := by
      intro j hj
      exact (mul_eq_zero.mp (vanish j hj)).resolve_right
        (fun h => hi (distinct (sub_eq_zero.mp h) ▸ hj))
    intro j hj
    rcases Finset.mem_insert.mp hj with rfl | h
    · have start := zero 0 (Nat.zero_lt_succ _)
      simp only [pow_zero, mul_one, Finset.sum_insert hi, Finset.sum_eq_zero rest,
        add_zero] at start
      exact start
    · exact rest j h


/-- Gaussian factors and nonzero projected displacements can be divided out.
The zero displacement makes no contribution at orders one through n. -/
theorem quiet {n : ℕ} (z g c : Fin n → ℂ) (sep : Function.Injective z)
    (nz : ∀ i, z i ≠ 0) (ng : ∀ i, g i ≠ 0)
    (test : ∀ k : Fin n, ∑ i, c i * g i * z i ^ (k.val + 1) = 0) :
    c = 0 := by
  have hv : (fun i => c i * g i * z i) = 0 := by
    have vanish := moments z sep Finset.univ (fun i => c i * g i * z i) (by
      intro k hk
      have bound : k < n := by simpa using hk
      simpa only [pow_succ', mul_assoc] using test ⟨k, bound⟩)
    exact funext (fun i => vanish i (Finset.mem_univ i))
  funext i
  have hi : c i * (g i * z i) = 0 := by
    rw [← mul_assoc]
    exact congrFun hv i
  exact (mul_eq_zero.mp hi).resolve_right (mul_ne_zero (ng i) (nz i))

/-- A zero total of the squared tests forces every record, including unread
reset records, to have just its free matrix element times its idle weight.
Each record may have its own number of distinct nonzero displacements. -/
theorem allRecords {R : Type*} [Fintype R] (n : R → ℕ)
    (z g c : ∀ r, Fin (n r) → ℂ) (sep : ∀ r, Function.Injective (z r))
    (nz : ∀ r i, z r i ≠ 0) (ng : ∀ r i, g r i ≠ 0)
    (loss : (∑ r, ∑ k : Fin (n r), Complex.normSq
      (∑ i, c r i * g r i * z r i ^ (k.val + 1))) = 0)
    (read : ∀ r, Fin (n r) → ℂ) (idle free : R → ℂ) (r : R) :
    idle r * free r + ∑ i, c r i * read r i = idle r * free r := by
  have row := (Finset.sum_eq_zero_iff_of_nonneg (fun _ _ =>
    Finset.sum_nonneg (fun _ _ => Complex.normSq_nonneg _))).mp loss r (Finset.mem_univ r)
  have test := (Finset.sum_eq_zero_iff_of_nonneg
    (fun _ _ => Complex.normSq_nonneg _)).mp row
  have h := quiet (z r) (g r) (c r) (sep r) (nz r) (ng r)
    (fun k => Complex.normSq_eq_zero.mp (test k (Finset.mem_univ k)))
  simp [h]

/-- For two paths the interference weight B cannot be more negative than
−A. The increase in the arrival rate has a sharp bound from the blank. -/
theorem contrast (A B V T : ℝ) (arms : 0 ≤ A + B) (drop : T ≤ V) :
    (1 - V) * ((A + B * T) - (A + B * V)) ≤ (V - T) * (A + B * V) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr drop) arms]

theorem saturates (A V T : ℝ) :
    (1 - V) * ((A - A * T) - (A - A * V)) = (V - T) * (A - A * V) := by
  ring

assert_no_sorry moments
assert_no_sorry quiet
assert_no_sorry allRecords
assert_no_sorry contrast
assert_no_sorry saturates
end ReciprocalSeam.CatalogueSource.Quiet
