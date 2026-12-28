import Lean.Elab.Tactic.Omega

namespace LevelIndexedRepair.PathPhase

/-- Project a path of matched working payments to its two endpoint lanes and length.
    The only rule needed is that each additional payment changes the lane. -/
inductive Walk : Bool → Bool → Nat → Prop where
  | empty (a : Bool) : Walk a a 0
  | step {a b n} : Walk a b n → Walk a (!b) (n + 1)

theorem lengthParity {a b n} (h : Walk a b n) :
    n % 2 = if a = b then 0 else 1 := by
  induction h with
  | empty => simp
  | @step b n _ ih =>
    cases a <;> cases b <;> simp_all <;> omega

/-- The sign gained by negating each hop factor is the same on two paths with
    the same endpoints. This says nothing about whether a mode has a hop phase. -/
theorem sameSign {a b m n} (p : Walk a b m) (q : Walk a b n) :
    m % 2 = n % 2 :=
  (lengthParity p).trans (lengthParity q).symm

end LevelIndexedRepair.PathPhase
