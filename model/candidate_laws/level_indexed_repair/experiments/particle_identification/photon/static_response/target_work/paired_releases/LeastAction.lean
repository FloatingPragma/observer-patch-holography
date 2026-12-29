import Std

/-! A bound on issue counts from a comparison script. The list of homes is the
payer roster; each home occurs once in the application. `door u i` is the
receiver of the (zero-indexed) ith payment from u, or none for a collector.
The ring instantiation uses the cyclic three-door lists in the observer charts. -/

namespace PairedReleases

variable {V : Type} [DecidableEq V]

/-- Receipts at x from the first n issues of one payer. -/
def fromPrefix (door : V → Nat → Option V) (u x : V) : Nat → Nat
  | 0 => 0
  | n + 1 => fromPrefix door u x n + if door u n = some x then 1 else 0

private theorem fromPrefix_mono (door : V → Nat → Option V) (u x : V)
    {m n : Nat} (h : m ≤ n) : fromPrefix door u x m ≤ fromPrefix door u x n := by
  induction h with
  | refl => exact Nat.le_refl _
  | step _ ih =>
    simp only [fromPrefix]
    omega

/-- Incoming payments from the prefixes of all the payers' door lists. -/
def incoming (door : V → Nat → Option V) (counts : V → Nat) (x : V) : List V → Nat
  | [] => 0
  | u :: homes => fromPrefix door u x (counts u) + incoming door counts x homes

private theorem incoming_mono (door : V → Nat → Option V) (x : V)
    (homes : List V) {a b : V → Nat} (h : ∀ u, a u ≤ b u) :
    incoming door a x homes ≤ incoming door b x homes := by
  induction homes with
  | nil => exact Nat.le_refl _
  | cons u _ ih => exact Nat.add_le_add (fromPrefix_mono door u x (h u)) ih

def bump (counts : V → Nat) (payer : V) := fun u =>
  if u = payer then counts u + 1 else counts u

/-- An issue can fire exactly when the initial deposits plus observed receipts
cover all previous issues at that payer and leave at least two units. -/
inductive Reachable (homes : List V) (door : V → Nat → Option V) (initial : V → Nat) :
    (V → Nat) → Prop
  | zero : Reachable homes door initial (fun _ => 0)
  | pay {counts : V → Nat} {payer : V} :
      Reachable homes door initial counts →
      counts payer + 2 ≤ initial payer + incoming door counts payer homes →
      Reachable homes door initial (bump counts payer)

/-- Every feasible prefix stays below a stable comparison script. The script
need never itself be a feasible sequence of issues. -/
theorem leastAction {homes : List V} {door : V → Nat → Option V} {initial bound counts : V → Nat}
    (stable : ∀ u, initial u + incoming door bound u homes ≤ bound u + 1)
    (run : Reachable homes door initial counts) : ∀ u, counts u ≤ bound u := by
  induction run with
  | zero => intro u; exact Nat.zero_le _
  | @pay c v _ enabled ih =>
    intro u
    by_cases h : u = v
    · subst u
      have incomingLe := incoming_mono door v homes ih
      have finalLe := stable v
      simp [bump]
      omega
    · simpa [bump, h] using ih u

end PairedReleases
