/-!
A cost in grants for a common remote job. The two preparation bits
record which terminal debits have already occurred. A bid is a list
of sites. Reading counts come from the measured apparatus, not this file.
-/
namespace ExitWork

variable {V : Type}

def Minimum (read : Bool → Bool → List V → Nat) (q : Nat)
    (left right : Bool) (p : Nat) : Prop :=
  (∃ bid, bid.length = p ∧ q ≤ read left right bid) ∧
    ∀ bid, q ≤ read left right bid → p ≤ bid.length

/-- Test a blank, all one-site alternatives and the two orders.
    Completing the missing payments on the two singles reproduces
    the double's response. Their zero-bid readings are measured too. -/
theorem four_prices (read : Bool → Bool → List V → Nat) (a b : V) (q : Nat)
    (blank : read false false [] < q)
    (one : ∀ v, read false false [v] < q)
    (left : read true false [] < q)
    (right : read false true [] < q)
    (both : q ≤ read true true [])
    (lr : read false false [a,b] = read true true [])
    (afterA : read true false [b] = read true true [])
    (afterB : read false true [a] = read true true []) :
    Minimum read q false false 2 ∧ Minimum read q true false 1 ∧
    Minimum read q false true 1 ∧ Minimum read q true true 0 := by
  refine ⟨⟨⟨[a,b], rfl, lr.symm ▸ both⟩, ?_⟩,
    ⟨⟨[b], rfl, afterA.symm ▸ both⟩, ?_⟩,
    ⟨⟨[a], rfl, afterB.symm ▸ both⟩, ?_⟩,
    ⟨⟨[], rfl, both⟩, fun _ _ => Nat.zero_le _⟩⟩
  · intro bid ok
    match bid with
    | [] => exact False.elim ((Nat.not_le.mpr blank) ok)
    | [v] => exact False.elim ((Nat.not_le.mpr (one v)) ok)
    | _ :: _ :: _ => simp
  · intro bid ok
    cases bid with
    | nil => exact False.elim ((Nat.not_le.mpr left) ok)
    | cons => simp
  · intro bid ok
    cases bid with
    | nil => exact False.elim ((Nat.not_le.mpr right) ok)
    | cons => simp

/-- Apply per source. Counting all issues across the interruption
    and probe in either order gives the same sum by same_budget_counts.
    If the interruption before the probe is silent here, no old
    positive count can be lost. -/
theorem quiet_interruption (probe later extra quiet : Nat)
    (commute : probe + extra = quiet + later) (silent : quiet = 0) :
    probe ≤ later := by omega

/-- Compare the measurement window to the entire settled run.
    The order-invariant full count can exclude even a late bid. -/
theorem every_window (during before after total k : Nat)
    (split : before + during + after = total) (low : total < k) :
    during < k := by omega

end ExitWork
