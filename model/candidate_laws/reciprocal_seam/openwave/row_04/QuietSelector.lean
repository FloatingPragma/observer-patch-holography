import Std

/-! Row 4, strict descent as an independent selector on *sharp material
readings*. A contact sees two bounded loads. The admissible relation is either
the identity on the ordered load/charge readings or a conservative step with
strictly smaller squared load. This is the projection of the pre-existing
local quotient repair rule, not a claim about the fate of hidden phases.
Publication of a new receipt is separate from a change of material readings. -/

namespace ReciprocalSeam.QuietSelector

abbrev Load := Fin 3
abbrev Reading := Load × Int
abbrev Pair := Reading × Reading

def loss (a b : Load) : Nat := a.val * a.val + b.val * b.val

def descends (a b a' b' : Load) : Prop :=
  a'.val + b'.val = a.val + b.val ∧ loss a' b' < loss a b

/-- Every mass-preserving strict local descent on the bounded load alphabet,
with its endpoints kept ordered. It is not an assumed ready predicate. -/
theorem descent_iff : ∀ a b a' b' : Load,
    descends a b a' b' ↔ ((a = 0 ∧ b = 2) ∨ (a = 2 ∧ b = 0)) ∧ a' = 1 ∧ b' = 1 := by
  unfold descends loss
  decide

def repairProjection (before after : Pair) : Prop :=
  after = before ∨ descends before.1.1 before.2.1 after.1.1 after.2.1

/-- No completed primary repair can change its observer-visible two-endpoint
record at a load-one source. The source may be either endpoint. -/
theorem fixed_if_single (before after : Pair)
    (single : before.1.1 = 1 ∨ before.2.1 = 1)
    (oper : repairProjection before after) : after = before := by
  rcases oper with identical | drop
  · exact identical
  · have shape := (descent_iff _ _ _ _).mp drop
    rcases single with left | right
    · simp [left] at shape
    · simp [right] at shape

def charged : Reading := (1, -3)

/-- If a local contact touches this observer, order the pair with its readout
first. Otherwise that contact leaves the observer's readout fixed. -/
def homeStep (before after : Reading) : Prop :=
  after = before ∨ ∃ peer peer' : Reading, repairProjection (before, peer) (after, peer')

/-- Arbitrarily many admissible material services preserve the identified
single at its own observing address. These indices are local ordered receipts,
not a clock period. Neither a designated quiet undo nor a phase premise occurs. -/
theorem charge_at_each_receipt (read : Nat → Reading)
    (born : read 0 = charged) (last : Nat)
    (step : ∀ k < last, homeStep (read k) (read (k + 1))) :
    ∀ k ≤ last, read k = charged := by
  intro k
  induction k with
  | zero => exact fun _ => born
  | succ k ih =>
    intro bounded
    have earlier : k < last := bounded
    have atHome := ih (Nat.le_of_lt earlier)
    rcases step k earlier with idle | ⟨peer, peer', admitted⟩
    · exact idle.trans atHome
    · have pairEq := fixed_if_single (read k, peer) (read (k + 1), peer')
        (Or.inl (congrArg Prod.fst atHome)) admitted
      exact (congrArg Prod.fst pairEq).trans atHome

/-- The full exchange control preserves both loads, total charge and the
squared-load score. It is not a no-write primary repair because it changes
the independently readable addressed charges without strict descent. -/
theorem neutral_exchange_is_not_a_quiet_repair :
    ¬ repairProjection (charged, ((1 : Load), 0)) (((1 : Load), 0), charged) := by
  unfold repairProjection charged descends loss
  decide

#print axioms descent_iff
#print axioms fixed_if_single
#print axioms charge_at_each_receipt
#print axioms neutral_exchange_is_not_a_quiet_repair

end ReciprocalSeam.QuietSelector
