import Mathlib.Analysis.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.Util.AssertNoSorry

/-!
A distinguishable path contributes more than the other intermediate labels can
cancel. The first inequality applies in particular to the Hilbert space of
random complex amplitudes with finite second moment.
-/
namespace V5Common.Clocks

open Finset

theorem separated {ι E : Type*} [Fintype ι] [DecidableEq ι] [NormedAddCommGroup E]
    (a b : ι → E) (y : ι) (h : ∑ k, a k = ∑ k, b k) :
    |‖a y‖ - ‖b y‖| ≤ ∑ k ∈ univ.erase y, (‖a k‖ + ‖b k‖) := by
  have h' : a y - b y = (∑ k ∈ univ.erase y, b k) - (∑ k ∈ univ.erase y, a k) := by
    rw [sub_eq_sub_iff_add_eq_add, add_comm (a y),
      sum_erase_add _ a (mem_univ y), sum_erase_add _ b (mem_univ y)]
    exact h
  calc
    _ ≤ ‖a y - b y‖ := abs_norm_sub_norm_le _ _
    _ = _ := congrArg norm h'
    _ ≤ ‖∑ k ∈ univ.erase y, b k‖ + ‖∑ k ∈ univ.erase y, a k‖ :=
      norm_sub_le _ _
    _ ≤ _ := by
      rw [sum_add_distrib, add_comm]
      exact add_le_add (norm_sum_le _ _) (norm_sum_le _ _)

theorem reference {ι : Type*} [Fintype ι] [DecidableEq ι] (U V : Matrix ι ι ℂ)
    (x y z : ι) (h : V * U = U * V) :
    |‖V z y‖ * ‖U y x‖ - ‖U z y‖ * ‖V y x‖| ≤
      ∑ k ∈ univ.erase y, (‖V z k‖ * ‖U k x‖ + ‖U z k‖ * ‖V k x‖) := by
  have he := congrArg (fun M : Matrix ι ι ℂ => M z x) h
  simp only [Matrix.mul_apply] at he
  simpa only [norm_mul] using separated (fun k => V z k * U k x)
    (fun k => U z k * V k x) y he

assert_no_sorry separated
assert_no_sorry reference
end V5Common.Clocks
