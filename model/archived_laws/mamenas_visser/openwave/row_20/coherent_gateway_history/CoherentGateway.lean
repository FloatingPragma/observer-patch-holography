import Mathlib

namespace CoherentGateway

/-- A receiver carrying arbitrary local memory sees the same history when
the complete posted input word and its initial local preparation agree. -/
theorem replay_receiver {Local Word LocalRead : Type*}
    (turn : Local → Word → Local) (read : Local → LocalRead)
    (recorded live : List Word) (a b : Local)
    (initial : a = b) (sameWord : recorded = live) :
    read (recorded.foldl turn a) = read (live.foldl turn b) := by
  subst b
  subst live
  rfl

/-- Endpoint-local material and reserve balances force a zero corrected pair
even on a word with raw source loss and raw receiver gain. -/
theorem paid_joint_event
    (sourceBefore sourceAfter sourceReserveBefore sourceReserveAfter
      receiverBefore receiverAfter receiverReserveBefore receiverReserveAfter : ℤ)
    (source : sourceAfter + sourceReserveAfter = sourceBefore + sourceReserveBefore)
    (receiver : receiverAfter + receiverReserveAfter = receiverBefore + receiverReserveBefore) :
    (sourceBefore - sourceAfter - (sourceReserveAfter - sourceReserveBefore),
      receiverAfter - receiverBefore - (receiverReserveBefore - receiverReserveAfter)) = (0, 0) := by
  congr 1 <;> omega

end CoherentGateway
