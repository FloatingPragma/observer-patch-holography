import Mathlib.Algebra.Polynomial.Monic
import Mathlib.Data.Real.Basic
import Mathlib.RingTheory.IntegralClosure.IsIntegral.Defs
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.MonicWait

open Polynomial

/-- Electric response in a mode of eigenvalue t, for an initial electric impulse. -/
def p : ℕ → ℝ → ℝ
  | 0, _ => 1
  | 1, t => 1 - t
  | n + 2, t => (2 - t) * p (n + 1) t - p n t

/-- Multiplying the response by the alternating sign makes its leading term monic. -/
noncomputable def q : ℕ → ℤ[X]
  | 0 => 1
  | 1 => X - C 1
  | n + 2 => (X - C 2) * q (n + 1) - q n

theorem monic_degree (n : ℕ) : (q n).Monic ∧ (q n).natDegree = n := by
  induction n using Nat.twoStepInduction with
  | zero => exact ⟨monic_one, natDegree_one⟩
  | one => exact ⟨monic_X_sub_C 1, natDegree_X_sub_C 1⟩
  | more n h k =>
    have d : ((X - C 2) * q (n + 1)).natDegree = n + 2 := by
      rw [(monic_X_sub_C 2).natDegree_mul k.1, natDegree_X_sub_C, k.2]
      omega
    have lt : (q n).natDegree < ((X - C 2) * q (n + 1)).natDegree := by
      rw [h.2, d]
      omega
    rw [q]
    exact ⟨((monic_X_sub_C 2).mul k.1).sub_of_left (degree_lt_degree lt),
      (natDegree_sub_eq_left_of_natDegree_lt lt).trans d⟩

theorem eval_q (n : ℕ) (t : ℝ) :
    (q n).eval₂ (algebraMap ℤ ℝ) t = (-1 : ℝ)^n * p n t := by
  induction n using Nat.twoStepInduction with
  | zero => simp [q, p]
  | one => simp [q, p]
  | more n h k =>
    rw [q, eval₂_sub, eval₂_mul, eval₂_sub, eval₂_X, eval₂_C, k, h, p]
    simp only [map_ofNat, pow_succ]
    ring

/-- An exact return after any positive number of free updates forces integrality. -/
theorem integral_of_return {n : ℕ} {t : ℝ} (hn : 0 < n) (h : p n t = 1) :
    IsIntegral ℤ t := by
  obtain ⟨mon, deg⟩ := monic_degree n
  refine ⟨q n - C ((-1 : ℤ)^n), mon.sub_of_left (degree_lt_degree ?_), ?_⟩
  · rwa [natDegree_C, deg]
  · rw [eval₂_sub, eval_q, h, eval₂_C]
    simp

assert_no_sorry monic_degree
assert_no_sorry eval_q
assert_no_sorry integral_of_return

end ReciprocalSeam.MonicWait
