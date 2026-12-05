/-
Abstract statement behind the census of experiment E of row 19 (pay_census.py beside this file). Check from the
RER root with

  (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/experiments/joint_record_payment/SharpRecords.lean)

The experiment compares a formed pair with the same pair after a known sign reversal of one member. The two arms
carry the same sharp words, with amplitudes that differ by a number of unit size on each word.

What this file proves. For a type `W` of words, `move σ χ` sends the amplitude `a` of the word `w` to the amplitude
`χ w * a` of the word `σ w`, for a bijection `σ` of `W` and any factor `χ`, and `reverse z` multiplies the amplitude
of every word `w` by `z w`.
  * `run_reverse`: after any list of such maps the reversed arm is a reversal of the formed arm, by numbers of unit
    size.
  * `weight_eq`: every word has the same weight in the two arms. `W` is any type.
  * `record_law_eq`: for a finite type `W`, every function of the word has the same law in the two arms.
  * `mixture_law_eq`: the same for the fair mixture of the two arms.

What it does not prove. The file holds no chart, no seam, no flux rule and no registered operation. That the
booked full exchange with its flux transport, the quiet repair, the abstention and the face step on the sharp word
of every term are maps of the form `move σ χ` is read off their definitions in electric.py and is not formalized
here. The face step takes a word to a new word at each of twelve steps on one triangle (independent_check.py), so
the finite set of words that a run visits is not mapped to itself, and `record_law_eq`, which needs a finite type
of words, does not apply to a chart with a face as stated. There the equality of the laws follows from
`weight_eq`, summed over the finite set of words that carry weight, and that sum is not in this file. A booking
conditioned on a sharp record is no map of this form, since it can send two words to one. It is covered branch by
branch, as a mixture of runs, and this file does not state that argument. The strict write on a blank seam, its
adjoint, a port pulse and the joint reading of both stocks with their link are no such maps, and the file makes
no statement about them.
-/
import Mathlib.Data.Complex.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Fintype.Basic
import Mathlib.Logic.Equiv.Defs

namespace ReciprocalSeam.SharpRecords

open Complex

universe u v

variable {W : Type u}

/-- Move every sharp word by the bijection `σ` and multiply its amplitude by the weight `χ` of the
word it came from. -/
def move (σ : Equiv.Perm W) (χ : W → ℂ) (ψ : W → ℂ) : W → ℂ :=
  fun w => χ (σ.symm w) * ψ (σ.symm w)

/-- A reversal: multiply the amplitude of every sharp word `w` by the number `z w`. -/
def reverse (z : W → ℂ) (ψ : W → ℂ) : W → ℂ :=
  fun w => z w * ψ w

/-- Run a list of sharp-word operations, the first one first. -/
def run : List (Equiv.Perm W × (W → ℂ)) → (W → ℂ) → (W → ℂ)
  | [], ψ => ψ
  | op :: rest, ψ => run rest (move op.1 op.2 ψ)

/-- A sharp-word operation carries a reversal to a reversal. -/
theorem move_reverse (σ : Equiv.Perm W) (χ z ψ : W → ℂ) :
    move σ χ (reverse z ψ) = reverse (fun w => z (σ.symm w)) (move σ χ ψ) := by
  funext w
  simp only [move, reverse]
  ring

/-- After any sequence of sharp-word operations the reversed arm is a reversal of the formed arm,
by numbers of unit size. -/
theorem run_reverse (ops : List (Equiv.Perm W × (W → ℂ))) :
    ∀ (z ψ : W → ℂ), (∀ w, normSq (z w) = 1) →
      ∃ z' : W → ℂ, (∀ w, normSq (z' w) = 1) ∧
        run ops (reverse z ψ) = reverse z' (run ops ψ) := by
  induction ops with
  | nil =>
    intro z ψ hz
    exact ⟨z, hz, rfl⟩
  | cons op rest ih =>
    intro z ψ hz
    obtain ⟨z', hz', h⟩ :=
      ih (fun w => z (op.1.symm w)) (move op.1 op.2 ψ) (fun w => hz (op.1.symm w))
    refine ⟨z', hz', ?_⟩
    simp only [run]
    rw [move_reverse, h]

/-- Every sharp word has the same weight in the two arms. -/
theorem weight_eq (ops : List (Equiv.Perm W × (W → ℂ))) (z ψ : W → ℂ)
    (hz : ∀ w, normSq (z w) = 1) (w : W) :
    normSq (run ops (reverse z ψ) w) = normSq (run ops ψ w) := by
  obtain ⟨z', hz', h⟩ := run_reverse ops z ψ hz
  rw [h]
  simp [reverse, hz' w]

/-- Every sharp record `r`, a function of the sharp word, has the same law in the two arms: the
weight of each of its values `x` is equal. -/
theorem record_law_eq [Fintype W] {R : Type v} [DecidableEq R]
    (ops : List (Equiv.Perm W × (W → ℂ))) (z ψ : W → ℂ) (hz : ∀ w, normSq (z w) = 1)
    (r : W → R) (x : R) :
    (∑ w ∈ Finset.univ.filter (fun w => r w = x), normSq (run ops (reverse z ψ) w)) =
      ∑ w ∈ Finset.univ.filter (fun w => r w = x), normSq (run ops ψ w) := by
  apply Finset.sum_congr rfl
  intro w _
  exact weight_eq ops z ψ hz w

/-- The same for a fair unread mixture of the two arms: its law is the law of the formed arm. -/
theorem mixture_law_eq [Fintype W] {R : Type v} [DecidableEq R]
    (ops : List (Equiv.Perm W × (W → ℂ))) (z ψ : W → ℂ) (hz : ∀ w, normSq (z w) = 1)
    (r : W → R) (x : R) :
    ((1 : ℝ) / 2) * (∑ w ∈ Finset.univ.filter (fun w => r w = x), normSq (run ops ψ w)) +
      ((1 : ℝ) / 2) * (∑ w ∈ Finset.univ.filter (fun w => r w = x),
        normSq (run ops (reverse z ψ) w)) =
      ∑ w ∈ Finset.univ.filter (fun w => r w = x), normSq (run ops ψ w) := by
  rw [record_law_eq ops z ψ hz r x]
  ring

end ReciprocalSeam.SharpRecords

#print axioms ReciprocalSeam.SharpRecords.weight_eq
#print axioms ReciprocalSeam.SharpRecords.record_law_eq
#print axioms ReciprocalSeam.SharpRecords.mixture_law_eq
