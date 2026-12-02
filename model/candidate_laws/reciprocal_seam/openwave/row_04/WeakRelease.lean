import Mathlib.Data.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.Tactic.Ring

/-! Reciprocal Seam v3, primary material cut.

The exact source check supplies the blank-seam Gram matrix and both strict
write columns. The first lemma allows an arbitrary spectator on a quiet
contact. The final lemma predicts the joint signs of two aligned weak meters
on the released singlet. Neither lemma assigns a particle to this record.
-/

namespace ReciprocalSeam.WeakRelease

/-- Each column contains amplitudes conditional on one spectator basis index.
Undoing an isometric stage restores all columns, including their phases. -/
theorem quiet_with_reference {port collar ref : Type*}
    [Fintype port] [Fintype collar] [DecidableEq port]
    (stage : Matrix collar port ℂ) (undo : Matrix port collar ℂ)
    (gram : undo * stage = 1) (joint : Matrix port ref ℂ) :
    undo * (stage * joint) = joint := by
  rw [← Matrix.mul_assoc, gram, Matrix.one_mul]

/-- An allowed finite sequence of services that each restore the joint
amplitudes at the tracked stocks preserves every reader on those amplitudes. -/
theorem quiet_history {S R : Type*} (steps : List (S → S)) (joint : S)
    (read : S → R) (restores : ∀ f ∈ steps, ∀ s, f s = s) :
    read (steps.foldl (fun s f => f s) joint) = read joint := by
  induction steps generalizing joint with
  | nil => rfl
  | cons f tail ih =>
    simp only [List.foldl_cons, restores f List.mem_cons_self joint]
    apply ih
    exact fun g hg => restores g (List.mem_cons_of_mem _ hg)

/-- Twice the Born weight after summing the two collar-coin outcomes.
For analyzer rows (a,b) and (c,d), each strict-write column has amplitude
(ad−bc)/2 on each coin. Both orientations give the same two-stock signs. -/
def twiceWeight (a b c d : ℂ) : ℝ := Complex.normSq (a * d - b * c)

/-- Summing the Born weights of the orthogonal, unread collar-coin labels.
The two strict-write columns have the same sign convention at each coin. -/
theorem sum_collar_weights (a b c d : ℂ) :
    let amplitude := (a * d - b * c) / 2
    Complex.normSq amplitude + Complex.normSq amplitude = twiceWeight a b c d / 2 := by
  simp only [twiceWeight, Complex.normSq_div, Complex.normSq_ofNat]
  ring

/-- The rows of the same unitary analyzer at both sites have a determinant
of norm one. Same signs have zero weight; each ordered opposite pair has
probability one half. The strict output is entirely in the weak sector. -/
theorem aligned_release (a b c d : ℂ)
    (frame : Complex.normSq (a * d - b * c) = 1) :
    twiceWeight a b a b / 2 = 0 ∧ twiceWeight a b c d / 2 = 1 / 2 ∧
    twiceWeight c d a b / 2 = 1 / 2 ∧ twiceWeight c d c d / 2 = 0 := by
  have reverse : c * b - d * a = -(a * d - b * c) := by ring
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp [twiceWeight, mul_comm b a]
  · rw [twiceWeight, frame]
  · rw [twiceWeight, reverse, Complex.normSq_neg, frame]
  · simp [twiceWeight, mul_comm d c]

end ReciprocalSeam.WeakRelease
