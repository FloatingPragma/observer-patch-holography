import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The preparation, the stationary spectral reading and its physical calibration
are separate premises. The echo alone makes no momentum assignment. -/

namespace ReciprocalSeam.Row02.ChargeEcho
set_option autoImplicit false

/-- An arbitrary phase on the recorded charge commutes with a transfer kernel
whose nonzero entries preserve that reading, even with unread output labels. -/
theorem echo_entry {I J Q : Type*} (input : I → Q) (output : J → Q)
    (phase : Q → ℂ) (U : J → I → ℂ)
    (quiet : ∀ i j, U j i ≠ 0 → output j = input i) (i : I) (j : J) :
    phase (output j) * U j i = U j i * phase (input i) := by
  by_cases h : U j i = 0
  · rw [h, mul_zero, zero_mul]
  · rw [quiet i j h, mul_comm]

/-- No positive spectral weight at nonzero phase strictly inside one turn.
Nonnegative weights prohibit cancellation by additional spectral lines. -/
theorem elastic {J : Type*} [Fintype J] (weight angle : J → ℝ)
    (nonneg : ∀ j, 0 ≤ weight j) (norm : ∑ j, weight j = 1)
    (hit : ∑ j, weight j * Real.cos (angle j) = 1)
    (j : J) (seen : 0 < weight j) (branch : |angle j| < 2 * Real.pi) :
    angle j = 0 := by
  have loss : ∑ k, weight k * (1 - Real.cos (angle k)) = 0 := by
    simp_rw [mul_sub, mul_one]
    rw [Finset.sum_sub_distrib, norm, hit, sub_self]
  have hj := (Finset.sum_eq_zero_iff_of_nonneg
    (fun k _ => mul_nonneg (nonneg k) (sub_nonneg.mpr (Real.cos_le_one (angle k))))).mp
    loss j (Finset.mem_univ j)
  have e := sub_eq_zero.mp ((mul_eq_zero.mp hj).resolve_left seen.ne')
  exact (Real.cos_eq_one_iff_of_lt_of_lt (abs_lt.mp branch).1
    (abs_lt.mp branch).2).mp e.symm

/-- Zero recoil phase on this branch contradicts any nonzero momentum gain
on a free rest shell, regardless of the proposed rest energy. -/
theorem no_impulse {h K R c p : ℝ} (clock : h ≠ 0) (speed : c ≠ 0)
    (phase : h * K = 0) (shell : K * (2 * R + K) = c^2 * p^2) : p = 0 := by
  have zero := (mul_eq_zero.mp phase).resolve_left clock
  rw [zero, zero_mul] at shell
  exact sq_eq_zero_iff.mp ((mul_eq_zero.mp shell.symm).resolve_left (pow_ne_zero _ speed))

assert_no_sorry echo_entry
assert_no_sorry elastic
assert_no_sorry no_impulse

end ReciprocalSeam.Row02.ChargeEcho
