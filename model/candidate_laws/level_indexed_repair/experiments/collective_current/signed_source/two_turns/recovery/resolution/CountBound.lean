import Lean.Elab.Tactic.Omega

namespace LevelIndexedRepair.RecoveryCount

/-- Surplus at a site that has never received the meter's tag. Pending grants
are booked before measurement and can each be admitted only once. -/
def surplus (stock pending : Nat) : Nat := stock + pending - 1

/-- Projection of elementary ticket and grant events. The first counter sums
clean site surplus and clean tickets in flight. The second counts clean receipts
at the permanently tagged meter. The variable r contains unaffected terms. -/
inductive Event : Nat → Nat → Nat → Nat → Prop where
  | admitGrant (r s p n) : Event (r + surplus s (p+1)) n (r + surplus (s+1) p) n
  | issue (r s p n) (ready : 2 ≤ s) :
      Event (r + surplus s p) n (r + surplus (s-1) p + 1) n
  | deliverClean (r s p n) :
      Event (r + surplus s p + 1) n (r + surplus (s+1) p) n
  | countAtMeter (r n) : Event (r+1) n r (n+1)
  | loseTicket (r n) : Event (r+1) n r n
  | receiveFirstTag (r s p n) : Event (r + surplus s p) n r n
  | other (r n) : Event r n r n

theorem event_bound {b n b' n' : Nat} (h : Event b n b' n') :
    b' + n' ≤ b + n := by
  cases h <;> (try simp only [surplus]) <;> omega

inductive Prefix : Nat → Nat → Nat → Prop where
  | start (b) : Prefix b b 0
  | next {initial b n b' n'} : Prefix initial b n → Event b n b' n' →
      Prefix initial b' n'

/-- The bound holds at each finite causal prefix, including outstanding tickets. -/
theorem count_bound {initial b n : Nat} (h : Prefix initial b n) :
    b + n ≤ initial := by
  induction h with
  | start => omega
  | next _ e ih => exact Nat.le_trans (event_bound e) ih

end LevelIndexedRepair.RecoveryCount
