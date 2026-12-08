import Std

/-! Row 19, literal clause. The strict-descent selector of row 4 on the neutral
partner of a strict birth. A contact sees two bounded loads, and an admissible
primary repair either leaves the ordered load and charge readings as they are
or is a conservative step with strictly smaller squared load. The induction
over an owner's receipts is stated for every load-one reading. The neutral
partner reads load one and charge zero, its charged partner load one and charge
minus three thirds. No energy enters: the statements concern the readings of
load and charge alone. -/

namespace ReciprocalSeam.NeutralSingle

abbrev Load := Fin 3
abbrev Reading := Load × Int
abbrev Pair := Reading × Reading

def loss (a b : Load) : Nat := a.val * a.val + b.val * b.val

def descends (a b a' b' : Load) : Prop :=
  a'.val + b'.val = a.val + b.val ∧ loss a' b' < loss a b

/-- Every conservative strict descent on the bounded load alphabet. -/
theorem descent_iff : ∀ a b a' b' : Load,
    descends a b a' b' ↔ ((a = 0 ∧ b = 2) ∨ (a = 2 ∧ b = 0)) ∧ a' = 1 ∧ b' = 1 := by
  unfold descends loss
  decide

def repairProjection (before after : Pair) : Prop :=
  after = before ∨ descends before.1.1 before.2.1 after.1.1 after.2.1

/-- No completed primary repair changes the two readings of a contact that
holds a load-one stock at either end. -/
theorem fixed_if_single (before after : Pair)
    (single : before.1.1 = 1 ∨ before.2.1 = 1)
    (oper : repairProjection before after) : after = before := by
  rcases oper with identical | drop
  · exact identical
  · have shape := (descent_iff _ _ _ _).mp drop
    rcases single with left | right
    · simp [left] at shape
    · simp [right] at shape

/-- One receipt of an owner: no contact, or one admissible repair with a peer. -/
def homeStep (before after : Reading) : Prop :=
  after = before ∨ ∃ peer peer' : Reading, repairProjection (before, peer) (after, peer')

/-- A load-one reading stays at its owner through any number of admissible
receipts, whatever its charge. The indices are the owner's own ordered
receipts and no clock period. -/
theorem single_at_each_receipt (tag : Reading) (single : tag.1 = 1)
    (read : Nat → Reading) (born : read 0 = tag) (last : Nat)
    (step : ∀ k < last, homeStep (read k) (read (k + 1))) :
    ∀ k ≤ last, read k = tag := by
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
        (Or.inl ((congrArg Prod.fst atHome).trans single)) admitted
      exact (congrArg Prod.fst pairEq).trans atHome

def neutral : Reading := (1, 0)
def charged : Reading := (1, -3)

/-- The neutral partner keeps load one and charge zero at every receipt. -/
theorem neutral_at_each_receipt (read : Nat → Reading)
    (born : read 0 = neutral) (last : Nat)
    (step : ∀ k < last, homeStep (read k) (read (k + 1))) :
    ∀ k ≤ last, read k = neutral :=
  single_at_each_receipt neutral rfl read born last step

/-- Both partners of one strict birth keep their readings. The charge reader
that returns minus three thirds at the charged home returns zero at the
neutral home at every receipt of either owner. -/
theorem partners_at_each_receipt (readNeutral readCharged : Nat → Reading)
    (bornNeutral : readNeutral 0 = neutral) (bornCharged : readCharged 0 = charged)
    (last : Nat)
    (stepNeutral : ∀ k < last, homeStep (readNeutral k) (readNeutral (k + 1)))
    (stepCharged : ∀ k < last, homeStep (readCharged k) (readCharged (k + 1))) :
    ∀ k ≤ last, (readNeutral k).2 = 0 ∧ (readCharged k).2 = -3 := by
  intro k bounded
  have atNeutral := neutral_at_each_receipt readNeutral bornNeutral last stepNeutral k bounded
  have atCharged :=
    single_at_each_receipt charged rfl readCharged bornCharged last stepCharged k bounded
  exact ⟨by rw [atNeutral]; rfl, by rw [atCharged]; rfl⟩

/-- The four exchange controls of the replay. Each keeps the two loads, the
total charge and the squared-load score, and changes a load or a charge that
the home owner reads. None is an admissible primary repair. -/
theorem exchange_with_vacancy_is_no_repair :
    ¬ repairProjection (neutral, ((0 : Load), 0)) (((0 : Load), 0), neutral) := by
  unfold repairProjection neutral descends loss
  decide

theorem exchange_with_colour_is_no_repair :
    ¬ repairProjection (neutral, ((1 : Load), 1)) (((1 : Load), 1), neutral) := by
  unfold repairProjection neutral descends loss
  decide

theorem exchange_with_charged_is_no_repair :
    ¬ repairProjection (neutral, charged) (charged, neutral) := by
  unfold repairProjection neutral charged descends loss
  decide

theorem exchange_with_double_is_no_repair :
    ¬ repairProjection (neutral, ((2 : Load), -3)) (((2 : Load), -3), neutral) := by
  unfold repairProjection neutral descends loss
  decide

#print axioms single_at_each_receipt
#print axioms neutral_at_each_receipt
#print axioms partners_at_each_receipt
#print axioms exchange_with_vacancy_is_no_repair

end ReciprocalSeam.NeutralSingle
