import Std

/-! Row 4, the charge reading at an address is fixed by the flux readings of
its seams.

The two owners of a seam compare their loads and the oriented flux of that
seam, which both of them read with opposite signs. A completed primary service
is the identity on this compared record or a strict descent of the squared
load. No clause below assigns a rule to a charge reading. The electric seams
obey continuity: at every owner the outward flux sum less the charge is the
same before and after a registered operation. A service that leaves the
compared flux reading unchanged therefore leaves the charge reading unchanged,
and an exchange of a charged and a neutral single changes the flux reading of
its seam by one whole unit. Charges and fluxes are in thirds of the electric
unit. Event indices count the named owner's completed receipts. -/

namespace ReciprocalSeam.GaussAddress

abbrev Load := Fin 3

/-- What one owner holds around a service on one of its seams. -/
structure Owner where
  load : Load
  charge : Int
  /-- Outward flux on the serviced seam. -/
  flux : Int
  /-- Sum of the outward flux on the owner's other seams. -/
  rest : Int

/-- Outward flux sum less the charge. -/
def residual (o : Owner) : Int := o.flux + o.rest - o.charge

/-- Continuity at one endpoint of a two-endpoint service: the residual is kept
and the owner's other seams are not written. -/
def continuous (before after : Owner) : Prop :=
  residual after = residual before ∧ after.rest = before.rest

/-- An unchanged flux reading on the serviced seam fixes the charge reading. -/
theorem charge_fixed_by_flux (before after : Owner)
    (cont : continuous before after) (quiet : after.flux = before.flux) :
    after.charge = before.charge := by
  unfold continuous residual at cont
  omega

/-- The flux reading changes by exactly the charge that enters the owner. -/
theorem flux_change_is_charge_change (before after : Owner)
    (cont : continuous before after) :
    after.flux - before.flux = after.charge - before.charge := by
  unfold continuous residual at cont
  omega

def loss (a b : Load) : Nat := a.val * a.val + b.val * b.val

def descends (a b a' b' : Load) : Prop :=
  a'.val + b'.val = a.val + b.val ∧ loss a' b' < loss a b

/-- Every load-preserving strict descent on the bounded load alphabet. -/
theorem descent_iff : ∀ a b a' b' : Load,
    descends a b a' b' ↔ ((a = 0 ∧ b = 2) ∨ (a = 2 ∧ b = 0)) ∧ a' = 1 ∧ b' = 1 := by
  unfold descends loss
  decide

/-- The record that the two owners of a seam compare: both loads and the
oriented flux of the seam as the first owner reads it. -/
def compared (a b : Owner) : Load × Load × Int := (a.load, b.load, a.flux)

/-- A completed primary service on the compared record: the identity, or a
strict descent of the squared load. -/
def service (a b a' b' : Owner) : Prop :=
  compared a' b' = compared a b ∨ descends a.load b.load a'.load b'.load

/-- A load-one owner keeps its load and its charge through every completed
primary service that obeys continuity at its address. -/
theorem single_keeps_load_and_charge (a b a' b' : Owner)
    (single : a.load = 1)
    (oper : service a b a' b') (cont : continuous a a') :
    a'.load = a.load ∧ a'.charge = a.charge := by
  rcases oper with same | drop
  · have sameLoad : a'.load = a.load := congrArg (fun r => r.1) same
    have sameFlux : a'.flux = a.flux := congrArg (fun r => r.2.2) same
    exact ⟨sameLoad, charge_fixed_by_flux a a' cont sameFlux⟩
  · have shape := (descent_iff _ _ _ _).mp drop
    simp [single] at shape

/-- The same statement with the load-one owner at the second endpoint. The
second owner reads the seam's flux with the opposite sign. -/
theorem peer_single_keeps_load_and_charge (a b a' b' : Owner)
    (single : b.load = 1)
    (oper : service a b a' b') (cont : continuous b b')
    (opposite : b.flux = -a.flux) (opposite' : b'.flux = -a'.flux) :
    b'.load = b.load ∧ b'.charge = b.charge := by
  rcases oper with same | drop
  · have sameLoad : b'.load = b.load := congrArg (fun r => r.2.1) same
    have sameFlux : a'.flux = a.flux := congrArg (fun r => r.2.2) same
    have peerFlux : b'.flux = b.flux := by rw [opposite', opposite, sameFlux]
    exact ⟨sameLoad, charge_fixed_by_flux b b' cont peerFlux⟩
  · have shape := (descent_iff _ _ _ _).mp drop
    simp [single] at shape

/-- An exchange of a charged single, minus three thirds, and a neutral single
is no identity on the compared record: by continuity the flux reading of the
seam changes by one whole unit at the owner that held the charge. -/
theorem exchange_changes_flux (a a' : Owner)
    (cont : continuous a a') (before : a.charge = -3) (after : a'.charge = 0) :
    a'.flux = a.flux + 3 := by
  unfold continuous residual at cont
  omega

/-- The joint reading of load one and minus three thirds. -/
def charged : Load × Int := (1, -3)

/-- One completed receipt at the owner's address, as its load and charge
readings: no service on its seams, or a completed primary service on one of
them with continuity at the owner, for whatever flux readings that seam and
the owner's other seams carry. A source-free field step is of the first kind:
it writes no stock and keeps the outward flux sum. -/
def homeStep (before after : Load × Int) : Prop :=
  after = before ∨
  ∃ a a' peer peer' : Owner,
    (a.load, a.charge) = before ∧ (a'.load, a'.charge) = after ∧
    service a peer a' peer' ∧ continuous a a'

/-- Through every finite sequence of completed receipts the owner reads load
one and minus three thirds. No premise names a charge rule: the charge follows
from the compared flux readings. -/
theorem charged_at_each_receipt (read : Nat → Load × Int)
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
    rcases step k earlier with idle | ⟨a, a', peer, peer', isBefore, isAfter, oper, cont⟩
    · exact idle.trans atHome
    · have single : a.load = 1 := by
        have h := congrArg Prod.fst (isBefore.trans atHome)
        simpa [charged] using h
      have kept := single_keeps_load_and_charge a peer a' peer' single oper cont
      rw [← isAfter, ← atHome, ← isBefore, kept.1, kept.2]

#print axioms charge_fixed_by_flux
#print axioms flux_change_is_charge_change
#print axioms descent_iff
#print axioms single_keeps_load_and_charge
#print axioms peer_single_keeps_load_and_charge
#print axioms exchange_changes_flux
#print axioms charged_at_each_receipt

end ReciprocalSeam.GaussAddress
