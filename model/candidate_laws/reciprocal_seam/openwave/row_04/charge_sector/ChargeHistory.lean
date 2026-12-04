import Std

/-! Joint sharp load and electric-charge readings on the Reciprocal Seam port.
The assignments reproduce LOADS in model/experiments/joined_seam/replay.py
and CHARGE_THIRDS in model/candidate_laws/reciprocal_seam/electric.py.
Event indices count the named owner's comparable receipts. -/

namespace ReciprocalSeam.ChargeHistory

inductive Stock where
  | vacancy | colour₁ | colour₂ | colour₃ | upper | lower | double
  deriving DecidableEq

def load : Stock → Nat
  | .vacancy => 0
  | .double => 2
  | _ => 1

def chargeThirds : Stock → Int
  | .vacancy | .upper => 0
  | .colour₁ | .colour₂ | .colour₃ => 1
  | .lower | .double => -3

/-- Measuring load one and minus three thirds identifies precisely the lower
weak stock in the calibrated sharp alphabet. -/
theorem lower_iff_readings (s : Stock) :
    s = .lower ↔ load s = 1 ∧ chargeThirds s = -3 := by
  cases s <;> decide

/-- Local continuity concerns the signed transfer into the named owner at
each completed contact. Zero transfer and the subsequent load readings
suffice at every finite prefix, for any service producing those records. -/
theorem lower_at_each_receipt {Observer : Type} (owner : Observer)
    (stock : Observer → Nat → Stock) (transfer : Observer → Nat → Int)
    (last : Nat) (startLoad : load (stock owner 0) = 1)
    (startCharge : chargeThirds (stock owner 0) = -3)
    (booked : ∀ k < last, chargeThirds (stock owner (k + 1)) =
      chargeThirds (stock owner k) + transfer owner k)
    (zeroCurrent : ∀ k < last, transfer owner k = 0)
    (single : ∀ k < last, load (stock owner (k + 1)) = 1) :
    ∀ k ≤ last, stock owner k = .lower := by
  intro k
  induction k with
  | zero =>
    intro _
    exact (lower_iff_readings _).2 ⟨startLoad, startCharge⟩
  | succ k ih =>
    intro bound
    have earlier : k < last := bound
    have known := ih (Nat.le_of_lt earlier)
    apply (lower_iff_readings _).2
    refine ⟨single k earlier, ?_⟩
    rw [booked k earlier, known, zeroCurrent k earlier, Int.add_zero]
    rfl

/-- The measured total load and charge of an isolated pair constrain
both local port readings. A double plus a vacancy has charge minus three,
so it cannot realize this pair sector. -/
theorem both_lower_iff_totals (left right : Stock) :
    (left = .lower ∧ right = .lower) ↔
      load left + load right = 2 ∧ chargeThirds left + chargeThirds right = -6 := by
  cases left <;> cases right <;> decide

/-- An exchange or other comparison preserving these two totals at an isolated
contact between lower stocks cannot change either endpoint's sharp type. The
conclusion assigns neither a trajectory to identical stocks nor a phase. -/
theorem lower_pair_after_contact (left right nextLeft nextRight : Stock)
    (both : left = .lower ∧ right = .lower)
    (loadBalance : load nextLeft + load nextRight = load left + load right)
    (chargeBalance : chargeThirds nextLeft + chargeThirds nextRight =
      chargeThirds left + chargeThirds right) :
    nextLeft = .lower ∧ nextRight = .lower := by
  have totals := (both_lower_iff_totals left right).1 both
  exact (both_lower_iff_totals nextLeft nextRight).2
    ⟨loadBalance.trans totals.1, chargeBalance.trans totals.2⟩

end ReciprocalSeam.ChargeHistory
