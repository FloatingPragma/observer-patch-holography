import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Entropy of a total plus the mean logarithm of its record multiplicity.
All bin sizes are fixed during a variation. No area identification is used. -/

namespace ReciprocalSeam.QMultiplicity
open Real Finset
noncomputable section

variable {ι : Type*} [Fintype ι]

def H (p : ι → ℝ) : ℝ := -∑ i, p i * log (p i)

def corrected (d p : ι → ℝ) : ℝ := H p + ∑ i, p i * log (d i)

def KL (p b : ι → ℝ) : ℝ := ∑ i, p i * log (p i / b i)

/-- Finite identity, including bins with zero probability. -/
theorem balance {D : ℝ} {d p : ι → ℝ} (hD : 0 < D)
    (hd : ∀ i, 0 < d i) (hn : ∑ i, p i = 1) :
    corrected d p = log D - KL p (fun i => d i / D) := by
  have eq (i : ι) : p i * log (p i / (d i / D)) =
      p i * log (p i) - p i * log (d i) + p i * log D := by
    by_cases hi : p i = 0
    · simp [hi]
    rw [log_div hi (div_pos (hd i) hD).ne', log_div (hd i).ne' hD.ne']
    ring
  unfold corrected H KL
  simp_rw [eq]
  rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, hn]
  ring

private theorem strict_cell {x y : ℝ} (hx : 0 ≤ x) (hy : 0 < y) (ne : x ≠ y) :
    x - y < x * log (x / y) := by
  rcases hx.eq_or_lt with h | h
  · rw [← h, zero_mul]
    linarith
  have r := mul_lt_mul_of_pos_left
    (log_lt_sub_one_of_pos (div_pos hy h) (mt (div_eq_one_iff_eq h.ne').mp ne.symm)) h
  rw [mul_sub, mul_one, mul_div_cancel₀ _ h.ne', log_div hy.ne' h.ne'] at r
  rw [log_div h.ne' hy.ne']
  linarith only [r]

/-- Any other probability distribution gives strictly positive deficit. -/
theorem positive_deficit {p b : ι → ℝ} (hp : ∀ i, 0 ≤ p i) (hb : ∀ i, 0 < b i)
    (hn : ∑ i, p i = 1) (hm : ∑ i, b i = 1) (ne : p ≠ b) :
    0 < KL p b := by
  have small (i : ι) : p i - b i ≤ p i * log (p i / b i) := by
    by_cases e : p i = b i
    · simp [e, (hb i).ne']
    exact (strict_cell (hp i) (hb i) e).le
  obtain ⟨j, hj⟩ := Function.ne_iff.mp ne
  have step := sum_lt_sum (s := univ) (fun i _ => small i)
    ⟨j, mem_univ _, strict_cell (hp j) (hb j) hj⟩
  rw [sum_sub_distrib, hn, hm, sub_self] at step
  exact step

/-- Any differentiable path through the positive blank with zero total slope. -/
theorem stationary {D : ℝ} {d v : ι → ℝ} {p : ℝ → ι → ℝ}
    (hD : 0 < D) (hd : ∀ i, 0 < d i) (blank : ∀ i, p 0 i = d i / D)
    (path : ∀ i, HasDerivAt (fun t => p t i) (v i) 0)
    (mass : ∑ i, v i = 0) : HasDerivAt (fun t => corrected d (p t)) 0 0 := by
  have slope (i : ι) : HasDerivAt
      (fun t => -(p t i * log (p t i)) + p t i * log (d i)) (v i * (log D - 1)) 0 := by
    have h0 : p 0 i ≠ 0 := by rw [blank]; exact (div_pos (hd i) hD).ne'
    convert ((path i).mul ((path i).log h0)).neg.add ((path i).mul_const (log (d i))) using 1
    dsimp
    rw [mul_div_cancel₀ _ h0, blank, log_div (hd i).ne' hD.ne']
    ring
  have h := HasDerivAt.fun_sum (u := univ) fun i _ => slope i
  simp only [sum_add_distrib, sum_neg_distrib, ← sum_mul, mass, zero_mul] at h
  exact h

def bins (m : ℕ) (n : Fin (m+1)) : ℝ := m.choose n

theorem bins_pos (m : ℕ) (n : Fin (m+1)) : 0 < bins m n := by
  exact Nat.cast_pos.mpr (Nat.choose_pos (Nat.le_of_lt_succ n.isLt))

theorem bins_sum (m : ℕ) : ∑ n, bins m n = 2^m := by
  have h : (∑ n : Fin (m+1), m.choose n) = 2^m := by
    rw [Fin.sum_univ_eq_sum_range (fun n => m.choose n) (m+1), Nat.sum_range_choose]
  unfold bins
  exact_mod_cast h

theorem split_balance (m : ℕ) {p : Fin (m+1) → ℝ} (hn : ∑ i, p i = 1) :
    corrected (bins m) p = m * log 2 - KL p (fun i => bins m i / 2^m) := by
  rw [balance (pow_pos (by norm_num : (0:ℝ) < 2) m) (bins_pos m) hn, log_pow]

theorem blank_normalized (m : ℕ) : (∑ i, bins m i / 2^m) = 1 := by
  simp only [div_eq_mul_inv, ← sum_mul, bins_sum]
  exact mul_inv_cancel₀ (pow_pos (by norm_num : (0:ℝ) < 2) m).ne'

/-- Exact saturation criterion, even when some total frequencies vanish. -/
theorem split_maximum (m : ℕ) {p : Fin (m+1) → ℝ} (hp : ∀ i, 0 ≤ p i)
    (hn : ∑ i, p i = 1) :
    corrected (bins m) p ≤ m * log 2 ∧
    (corrected (bins m) p = m * log 2 ↔ p = fun i => bins m i / 2^m) := by
  let b := fun i => bins m i / 2^m
  have hb : ∀ i, 0 < b i := fun i =>
    div_pos (bins_pos m i) (pow_pos (by norm_num) m)
  rw [split_balance m hn]
  by_cases e : p = b
  · have zero : KL b b = 0 := by
      refine sum_eq_zero fun i _ => ?_
      rw [div_self (hb i).ne', log_one, mul_zero]
    change _ ∧ (_ ↔ p = b)
    rw [e, zero, sub_zero]
    exact ⟨le_rfl, ⟨fun _ => rfl, fun _ => rfl⟩⟩
  · have lt := positive_deficit hp hb hn (blank_normalized m) e
    exact ⟨(sub_lt_self _ lt).le, ⟨fun h => False.elim ((sub_lt_self _ lt).ne h),
      fun h => False.elim (e h)⟩⟩

theorem split_stationary (m : ℕ) {v : Fin (m+1) → ℝ} {p : ℝ → Fin (m+1) → ℝ}
    (blank : ∀ i, p 0 i = bins m i / 2^m)
    (path : ∀ i, HasDerivAt (fun t => p t i) (v i) 0)
    (mass : ∑ i, v i = 0) :
    HasDerivAt (fun t => corrected (bins m) (p t)) 0 0 :=
  stationary (pow_pos (by norm_num : (0:ℝ) < 2) m) (bins_pos m) blank path mass

assert_no_sorry balance
assert_no_sorry positive_deficit
assert_no_sorry stationary
assert_no_sorry bins_pos
assert_no_sorry bins_sum
assert_no_sorry split_balance
assert_no_sorry blank_normalized
assert_no_sorry split_maximum
assert_no_sorry split_stationary
end
end ReciprocalSeam.QMultiplicity
