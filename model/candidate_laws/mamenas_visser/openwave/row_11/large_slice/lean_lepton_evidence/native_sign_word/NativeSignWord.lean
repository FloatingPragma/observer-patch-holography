import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.NoncommRing

namespace OPH.MamenasVisser.NativeSignWord

/-- The unnormalized swap eigenspace projectors annihilate each other.
A repeat without a reset or turn cannot give the other sign. -/
theorem opposite_repeat_zero {R : Type*} [Ring R] {S : R} (hs : S * S = 1) :
    (1 + S) * (1 - S) = 0 ∧ (1 - S) * (1 + S) = 0 := by
  constructor
  · calc
      (1 + S) * (1 - S) = 1 - S * S := by noncomm_ring
      _ = 0 := by rw [hs, sub_self]
  · calc
      (1 - S) * (1 + S) = 1 - S * S := by noncomm_ring
      _ = 0 := by rw [hs, sub_self]

/-- In the orthogonal word register, routes that differ at the committed
live slot have zero cross term, even at equal public counts. -/
theorem signed_word_cross_term {Slot : Type*} [Fintype Slot]
    {first second : Slot → Bool} {live : Slot}
    (h : first live ≠ second live) (a b : ℂ) :
    (if first = second then a * star b else 0) = 0 := by
  classical
  exact if_neg (fun same => h (congrFun same live))

end OPH.MamenasVisser.NativeSignWord
