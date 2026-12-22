import Mathlib.Tactic

namespace OPH.MamenasVisser.RecordCustody

/-- The receiver of a faithfully copied bit can write the original
bit from the retained matching record. -/
theorem recover_copied_bit (localBit peer : Bool) (copied : localBit = peer) :
    (localBit.xor peer, peer) = (false, localBit) := by
  subst peer
  cases localBit <;> rfl

/-- The operation blanks either equal working copy without destroying
the other and is reversible on all two-bit inputs. -/
theorem xor_working_copy_involutive (x y : Bool) :
    ((x.xor y).xor y, y) = (x, y) := by
  cases x <;> cases y <;> rfl

/-- A common downstream tape cannot distinguish equal prior updates. -/
theorem same_tail {S : Type*} (left right : S) (tail : List (S → S))
    (equal_updates : left = right) :
    tail.foldl (fun x step => step x) left =
      tail.foldl (fun x step => step x) right := by
  rw [equal_updates]

end OPH.MamenasVisser.RecordCustody
