import Std.Tactic

/-! Ordinary reciprocal service. Counts are finite and refer to the same
interval on the paid records. No elapsed time belongs to the service order. -/
namespace HorizonInference

/-- Unmarked receipt bound at the next vertex if the preceding one has
at most n unmarked receipts in a no-answer interval. -/
def liftBound (n : Nat) : Nat := 3 * n + 20

theorem transferBound {r d k n : Nat} (discharge : r ≤ d+3)
    (rotates : d ≤ 3*k+2) (paid : k ≤ n+5) : r ≤ liftBound n := by
  unfold liftBound
  omega

def hops : Nat → Nat
  | 0 => 0
  | d+1 => liftBound (hops d)

/-- With no delivery at the final vertex, its clock cannot advance without
bound. A newly armed source has at most two last issues before the selected
door must be used. Different path lengths require no choice of a common clock. -/
theorem pathBound {d : Nat} (r : Nat → Nat) (start : r 0 = 0)
    (step : ∀ i, i < d → r (i+1) ≤ liftBound (r i)) : r d ≤ hops d := by
  induction d with
  | zero => simp [start, hops]
  | succ d ih =>
    have prev := ih (fun i hi => step i (by omega))
    have last := step d (by omega)
    change r (d+1) ≤ 3 * hops d + 20
    unfold liftBound at last
    omega

/-- Append the return walk to the outbound walk. A still-silent caller
cannot observe another credit above this finite bound on the whole walk. -/
theorem echoBound {d credits : Nat} (noReturn : credits ≤ hops (2*d))
    (past : hops (2*d) < credits) : False := by omega

end HorizonInference
