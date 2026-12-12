import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
A marked circulation sees a shortest route on a finite face chart.
The geometry, the trigger, and the local hand calibration are hypotheses.
-/

set_option autoImplicit false

namespace FirstMark

open Finset

variable {F : Type*} [Fintype F]

/-- u is the face coefficient of the difference of two electric
circulations. v is the magnetic difference times the step. On an
oriented chart K = -h² diag(1/A) Cᵀ C. -/
structure Survey (F : Type*) [Fintype F] where
  distance : F → ℕ
  u : ℕ → F → ℝ
  v : ℕ → F → ℝ
  K : F → F → ℝ
  support : ∀ i j, distance j + 1 < distance i → K i j = 0
  outward : ∀ i j, distance i = distance j + 1 → 0 ≤ K i j
  prior : ∀ i, 0 < distance i → ∃ j, distance i = distance j + 1 ∧ 0 < K i j
  origin : ∀ i, distance i = 0 → u 0 i = 1
  quiet : ∀ i, 0 < distance i → u 0 i = 0
  still : ∀ i, v 0 i = 0
  kick : ∀ n i, v (n+1) i = v n i + ∑ j, K i j * u n j
  advance : ∀ n i, u (n+1) i = u n i + v (n+1) i

variable (s : Survey F)

/-- A reader sees neither signal before the measured route depth. -/
theorem dark (n : ℕ) (i : F) (far : n < s.distance i) :
    s.u n i = 0 ∧ s.v n i = 0 := by
  induction n generalizing i with
  | zero => exact ⟨s.quiet i far, s.still i⟩
  | succ n ih =>
    have old := ih i (by omega)
    have vanish : ∑ j, s.K i j * s.u n j = 0 := by
      apply sum_eq_zero
      intro j _
      by_cases near : s.distance j ≤ n
      · rw [s.support i j (by omega), zero_mul]
      · rw [(ih j (by omega)).1, mul_zero]
    rw [s.advance, s.kick, vanish, old.1, old.2, zero_add, zero_add]
    exact ⟨rfl, rfl⟩

/-- The first nonzero mark is a positive sum over its preceding layer.
No later pulse or detector threshold enters this ideal support result. -/
theorem front (n : ℕ) (i : F) (atFront : s.distance i = n) :
    0 < s.u n i ∧ (0 < n → s.v n i = s.u n i) := by
  induction n generalizing i with
  | zero =>
    rw [s.origin i atFront]
    exact ⟨zero_lt_one, fun h => by omega⟩
  | succ n ih =>
    have old := dark s n i (by omega)
    have mark : 0 < ∑ j, s.K i j * s.u n j := by
      apply sum_pos'
      · intro j _
        rcases lt_trichotomy (s.distance j) n with h | h | h
        · rw [s.support i j (by omega), zero_mul]
        · exact mul_nonneg (s.outward i j (by omega)) (ih j h).1.le
        · rw [(dark s n j h).1, mul_zero]
      · obtain ⟨j, dj, hj⟩ := s.prior i (by omega)
        exact ⟨j, mem_univ _, mul_pos hj (ih j (by omega)).1⟩
    rw [s.advance, old.1, zero_add, s.kick, old.2, zero_add]
    exact ⟨mark, fun _ => rfl⟩

/-- Calibration by two waits cannot distinguish a source-dependent
round trip from a common change of calibration without a steady hand. -/
theorem echo (outbound inbound wait₀ wait₁ a b : ℝ) :
    a * (outbound + wait₁ + inbound) * (b * wait₀) -
    a * (outbound + wait₀ + inbound) * (b * wait₁) =
    a * (outbound + inbound) * (b * wait₀ - b * wait₁) := by
  ring

assert_no_sorry dark
assert_no_sorry front
assert_no_sorry echo
#print axioms dark
#print axioms front
#print axioms echo
end FirstMark
