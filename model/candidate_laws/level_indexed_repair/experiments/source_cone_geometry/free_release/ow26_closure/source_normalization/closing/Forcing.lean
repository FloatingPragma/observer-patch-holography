import Std

/-!
A work reading on any space of operational equivalence classes.
The turn hypothesis uses four added units, so the payer can initially be vacant.
The step is the common credit for one grant. Only cancellation is needed.
-/

namespace OPH.ExteriorClosing

variable {V X M : Type}

inductive Priced (rim : V → Prop) (turn : V → V → V → V → Prop) : V → Prop
  | start {u : V} : rim u → Priced rim turn u
  | force {v i j k : V} : turn v i j k →
      Priced rim turn v → Priced rim turn j → Priced rim turn k → Priced rim turn i

/-- One full turn at v after four grants there has the same working result
as four grants distributed one each to i, j, k and v. No assumption about
the work reading of a combination of distant homes enters the induction. -/
theorem price_by_turns
    (rim : V → Prop) (turn : V → V → V → V → Prop)
    (grant : V → X → X) (read : X → M) (step : M → M)
    (cancel : ∀ {a b}, step a = step b → a = b)
    (full : ∀ v i j k, turn v i j k → ∀ x,
      grant v (grant v (grant v (grant v x))) =
      grant v (grant j (grant k (grant i x))))
    (base : ∀ v, rim v → ∀ x, read (grant v x) = step (read x))
    {u : V} (h : Priced rim turn u) :
    ∀ x, read (grant u x) = step (read x) := by
  induction h with
  | start hv => exact base _ hv
  | @force v i j k t _ _ _ hv hj hk =>
    intro x
    have r := congrArg read (full v i j k t x)
    rw [hv, hv, hv, hv, hv, hj, hk] at r
    exact (cancel (cancel (cancel r))).symm

#print axioms price_by_turns
end OPH.ExteriorClosing
